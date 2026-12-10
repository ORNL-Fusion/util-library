# -------------------------------------------------------------------------------------------------------------------------
# Collection of bfield routines using EFIT/geqdsk as the bfield method. Adapted from general bfield routines
# so a lot of inefficiency currently. 
#
# JDL
# -------------------------------------------------------------------------------------------------------------------------

import argparse
import copy
import hashlib
from pathlib import Path
import re
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator


# Lightweight object wrapper for reading, plotting, and locating gfile x-points.
class geq():
    # Store the gfile name used when setting up the magnetic field.
    def __init__(self, gfile_name="gfile"):
        self.gfile_name = gfile_name
        pass

    # Read the gfile and find its x-points.
    def setup_bfield(self):        
        self.read_gfile(self.gfile_name)
        self.find_xpt()

    # Plot the separatrix and x-point markers on an existing axis.
    def plot(self,ax):
        psiFine = _refine_psi(self.g,self.g['R'][1:-1],self.g['Z'][1:-1],2)
        ax.plot(self.xpt_info['xpt1']['rx'],self.xpt_info['xpt1']['zx'],'rx')
        ax.plot(self.xpt_info['xpt2']['rx'],self.xpt_info['xpt2']['zx'],'rx')
        ax.contour(psiFine['r'],psiFine['z'],np.transpose(psiFine['psiN']),[1.0])
        ax.grid()        

    # Read and postprocess a gfile into this object.
    def read_gfile(self, gfile_name="gfile"):    
        self.g = readg_g3d(gfile_name)        
        
    # -------------------------------------------------------------------------------------------------------------------------
    # Find xpt(s) by searching for min(Bpol)
    # JDL
    # Refine the primary and mirrored x-point locations from minimum Bpol.
    def find_xpt(self):

        verbose = False
        
        # Tolerance used on refinement
        BpolTol = 1e-6

        # Make a first guess based on the boundary info. 
        # This won't work if the configuration is limited, so set 
        # a tolerance to see if the guess is sane.
        # If tolerance exceeded then set a larger search range
        firstGuessBpolTol = 1e-3      
        b = calc_bfield(self.g,self.g['rbdry'],self.g['zbdry'])
        ix = np.argmin(b['Bpol'])
        xpt1 = {'rx':self.g['rbdry'][ix],'zx':self.g['zbdry'][ix],'bpx':b['Bpol'][ix]}
        if verbose:
            print('Rough 1st x-point:',xpt1['rx'],xpt1['zx'],xpt1['bpx'])

        # Setup box for refined search
        dr = (self.g['R'][-1] - self.g['R'][0])
        dz = (self.g['Z'][-1] - self.g['Z'][0])
        if xpt1['bpx'] <= firstGuessBpolTol:
            dr = dr*.05
            dz = dz*.05
        else:    
            dr = dr*.15
            dz = dz*.10    

        xpt1 = _refine_xpt(self.g,xpt1,dr,dz,BpolTol)
        if verbose:
            print('Refined 1st x-point:',xpt1['rx'],xpt1['zx'],xpt1['bpx'])

        # Todo: make sure not off grid, b= None?
        # Guess up/down symmetric for 2nd x-point
        xpt2 = xpt1.copy()
        xpt2['zx'] = -xpt2['zx']
        b = calc_bfield(self.g,xpt2['rx'],xpt2['zx'])
        xpt2['bpx'] = b['Bpol']
        xpt2 = _refine_xpt(self.g,xpt2,dr,dz,BpolTol)
        if verbose:
            print('Refined 2nd x-point:',xpt2['rx'],xpt2['zx'],xpt2['bpx'])

        self.xpt_info = {'xpt1':xpt1,'xpt2':xpt2}
            
        return self

# -------------------------------------------------------------------------------------------------------------------------
# Calculate angle between magnetic field vector and a line segment in the RZ plane.
#
# R/Z1, R/Z2 ... start and end points used to calculate surface normal.
# Surface normal is (RZ2-RZ1,0)x(0,0,1) for (R,Z,phi), with phi coming out
# of the page. This means if wall elements are anticlockwise then the
# surface normal will point "out", away from the axis.
#
# npts is number of points to evaluate along this segment. 
# If npts == 1 the midpoint is used.
#
# P.alpha is the angle of incidence relative to the surface, i.e., the 
# incident flux is qdep = qprl*sin(P.alpha)
#
# P.beta is the angle in the poloidal plane between B and the surface normal
#
# JDL
# Evaluate magnetic incidence angles along one R-Z wall segment.
def calc_Bangle_g(g,R1,Z1,R2,Z2,npts=3):
    if npts < 1:
        print('Error: npts must be at least 1')
        return None
    
    if npts == 1:
        Reval = np.array([0.5*(R2 + R1)])
        Zeval = np.array([0.5*(Z2 + Z1)])
    else:
        Reval = np.linspace(R1,R2,npts)
        Zeval = np.linspace(Z1,Z2,npts)
    
    # This is normalized cross product of v21 = P2 - P1 with a unit vector in the toroidal direction
    # since only a single segment is allowed here, this is constant across the segment
    vNorm = np.array((Zeval[-1] - Z1,-Reval[-1] + R1,0))/np.sqrt((Reval[-1] - R1)**2 + (Zeval[-1] - Z1)**2)
    alphaDeg = np.full((npts,),np.nan)
    betaDeg  = np.full((npts,),np.nan)
    for i in range(npts):
        b = calc_bfield(g,Reval[i],Zeval[i])
        bVec = np.array((b['Br'],b['Bz'],b['Bt']))
        bNorm = bVec/np.linalg.norm(bVec)
        if b['ierr']:
            continue
            
        alphaDeg[i] = np.arcsin(np.dot(vNorm,bNorm))*180/np.pi
        
        bVec[2] = 0
        bNorm = bVec/np.linalg.norm(bVec)
        betaDeg[i] = np.arccos(np.dot(vNorm,bNorm))*180/np.pi
    
    return {'alphaDeg':alphaDeg,'betaDeg':betaDeg}    


# -------------------------------------------------------------------------------------------------------------------------
# Driver for fieldline following with parallel distance as integration variable
#
# JDL
# Follow one magnetic field line using parallel distance as the step variable.
def follow_fieldlines_rzphi_dl(g,Rstart,Zstart,phistart,dl,nsteps):
    # Number of equations for each ode system
    Neq = 3
    # Number of simultaneous systems to solve
    Nsys = 1
    
    if isinstance(nsteps,float):
        if nsteps.is_integer():
            nsteps = int(nsteps)            
    if not isinstance(nsteps,int):
        print('Error: nsteps must be an integer')
        return None
        
    y = np.empty((Neq*Nsys,))
    y[0::Neq] = Rstart
    y[1::Neq] = phistart
    y[2::Neq] = Zstart

    x = 0
    dx = dl
    
    this = _rk4_fixed_step_integrate_dl(y,x,dx,nsteps,g)

    r = np.asarray(this['yout'][:,0::Neq])
    phi = np.asarray(this['yout'][:,1::Neq])
    z = np.asarray(this['yout'][:,2::Neq])
    if Nsys == 1:
        r = r.reshape(-1)
        phi = phi.reshape(-1)
        z = z.reshape(-1)

    return {'r':r,'phi':phi,'z':z,
            'L':this['xout'],'ierr':this['ierr'],
            'iLastGood':this['iLastGood']}


    
# -------------------------------------------------------------------------------------------------------------------------
# Get magnetic field components from gfile, units of Tesla    
# also returns psi and psiN
# Evaluate magnetic field components, psi, and psiN from a postprocessed gfile.
def calc_bfield(g,R,Z):

    inds = _calc_interpolation_inds(g,R,Z)
    scalar_input = np.ndim(np.asarray(R)) == 0 and np.ndim(np.asarray(Z)) == 0

    # this applies g.ip_sign
    psi = calc_psi(g,R,Z,inds=inds)
    psiDerivs = calc_psi_derivs(g,R,Z,inds=inds)
    # so have to apply it again because ssi quantities will be flipped (if ip_sign = -1)
    psiN = (g['ip_sign']*psi - g['ssimag'])/(g['ssibry'] - g['ssimag'])

    Br = np.where(inds['ierr'], np.nan, -psiDerivs['dpsidz']/R)
    Bz = np.where(inds['ierr'], np.nan,  psiDerivs['dpsidr']/R)

    # Match the shape-preserving interpolation used by MATLAB.
    fpol = g['fpol_pp'](psiN)
    Bt  = np.where(psiN <= 1, fpol/R, g['bcentr']*g['rzero']/R)

    Bpol = np.sqrt(Br**2 + Bz**2)
    Btot = np.sqrt(Br**2 + Bz**2 + Bt**2)

    if scalar_input:
        return {
            'Br': float(Br),
            'Bz': float(Bz),
            'Bt': float(Bt),
            'Bpol': float(Bpol),
            'Btot': float(Btot),
            'psi': float(psi),
            'psiN': float(psiN),
            'ierr': bool(inds['ierr']),
        }

    return {'Br':Br,'Bz':Bz,'Bt':Bt,'Bpol':Bpol,'Btot':Btot,'psi':psi,'psiN':psiN,'ierr':inds['ierr']}


# Find the outboard boundary point nearest the magnetic-axis plane.
def _outboard_midplane_boundary_point(g):
    """Return the outboard LCFS intersection with the magnetic-axis plane."""
    rbdry = np.asarray(g.get('rbdry', []), dtype=float).reshape(-1)
    zbdry = np.asarray(g.get('zbdry', []), dtype=float).reshape(-1)
    if rbdry.size < 2 or rbdry.size != zbdry.size:
        raise ValueError('gfile does not contain a usable plasma boundary')

    zaxis = float(g['zmaxis'])
    candidates = []
    for i in range(rbdry.size):
        j = (i + 1) % rbdry.size
        r0, z0 = rbdry[i], zbdry[i]
        r1, z1 = rbdry[j], zbdry[j]
        if z0 == z1:
            if z0 == zaxis:
                candidates.extend((float(r0), float(r1)))
            continue
        if min(z0, z1) <= zaxis <= max(z0, z1):
            fraction = (zaxis - z0)/(z1 - z0)
            candidates.append(float(r0 + fraction*(r1 - r0)))

    if candidates:
        return max(candidates), zaxis

    i = int(np.argmax(rbdry))
    return float(rbdry[i]), float(zbdry[i])


# Diagnose whether a gfile likely stores psi in Wb or Wb/rad.
def diagnose_gfile_psi_units(g):
    """Compare gfile psi conventions with a circular-plasma Bpol estimate.

    The estimate treats the quoted plasma current as a filament at the
    magnetic axis. It is intended to expose a possible 2*pi normalization
    error, not to determine the convention automatically.
    """
    try:
        ip_values = np.asarray(g.get('cpasma', []), dtype=float).reshape(-1)
        if ip_values.size != 1 or not np.isfinite(ip_values[0]):
            raise ValueError('gfile does not contain a usable plasma current')
        plasma_current = abs(float(ip_values[0]))
        if plasma_current < 1.0e-6:
            raise ValueError('gfile plasma current is zero')

        raxis = float(g['rmaxis'])
        zaxis = float(g['zmaxis'])
        r, z = _outboard_midplane_boundary_point(g)
        rminor = float(np.hypot(r - raxis, z - zaxis))
        if r <= 0.0 or rminor <= 0.0:
            raise ValueError('outboard boundary point is not usable')

        derivatives = calc_psi_derivs(g, r, z)
        grad_psi = float(np.hypot(derivatives['dpsidr'], derivatives['dpsidz']))
        bpol_wb_per_rad = grad_psi/r
        bpol_wb = bpol_wb_per_rad/(2.0*np.pi)
        bpol_estimate = 4.0*np.pi*1.0e-7*plasma_current/(2.0*np.pi*rminor)

        values = (bpol_wb_per_rad, bpol_wb, bpol_estimate)
        if not all(np.isfinite(values)) or min(values) <= 0.0:
            raise ValueError('could not evaluate finite positive Bpol values')

        ratio_wb_per_rad = bpol_wb_per_rad/bpol_estimate
        ratio_wb = bpol_wb/bpol_estimate
        score_wb_per_rad = abs(np.log(ratio_wb_per_rad))
        score_wb = abs(np.log(ratio_wb))
        inferred_units = 'wb-per-rad' if score_wb_per_rad <= score_wb else 'wb'
        # A warning needs stronger evidence than a small difference in scores.
        suspect_wb = inferred_units == 'wb' and score_wb_per_rad - score_wb >= np.log(2.0)

        return {
            'available': True,
            'plasma_current': plasma_current,
            'r': r,
            'z': z,
            'rminor': rminor,
            'bpol_estimate': bpol_estimate,
            'bpol_wb_per_rad': bpol_wb_per_rad,
            'bpol_wb': bpol_wb,
            'ratio_wb_per_rad': ratio_wb_per_rad,
            'ratio_wb': ratio_wb,
            'score_wb_per_rad': score_wb_per_rad,
            'score_wb': score_wb,
            'inferred_units': inferred_units,
            'suspect_wb': suspect_wb,
        }
    except (KeyError, TypeError, ValueError) as exc:
        return {'available': False, 'reason': str(exc)}


# -------------------------------------------------------------------------------------------------------------------------
# Get psiN at a point from a gfile
# psiN = (psi(R,Z) - psi(axis))/(psi(boundary) - psi(axis))
# Evaluate normalized poloidal flux from a postprocessed gfile.
def calc_psiN(g,R,Z):
    # this applies g.ip_sign
    psi = calc_psi(g,R,Z)
    # so have to apply it again because ssi quantities will be flipped (if ip_sign = -1)
    psiN = (g['ip_sign']*psi - g['ssimag'])/(g['ssibry'] - g['ssimag'])    
    return psiN

# Geometry quantities share names with the MATLAB table and query outputs.
_RADIAL_FIELDS = ('phiTor', 'rTor', 'rSaarelma', 'dPhiTorDpsiN', 'drTorDx',
                  'drSaarelmaDx', 'dVdrTor', 'dVdrSaarelma', 'gradRTorSqAvg',
                  'gradRSaarelmaSqAvg', 'transportMetricRTor', 'transportMetricRSaarelma')
_GEOMETRY_FIELDS = ('psiN', 'x', 'areaRZ', 'volume', 'dVdx', 'gradXSqAvg',
                    'dpsiNdx', 'transportMetric', 'centroidR') + _RADIAL_FIELDS
_REFERENCE_FIELDS = ('b0Reference', 'r0Reference', 'toroidalFieldSign')
_RADIUS_DEFINITIONS = {
    'phiTorDefinition': 'Positive magnitude of enclosed total toroidal flux in Wb',
    'rTorDefinition': 'sqrt(phiTor/(pi*b0Reference))',
    'rSaarelmaDefinition': 'sqrt(r0Reference/pi * integral dR dZ/R over enclosed poloidal area)',
}


_EDGE_FIELDS = ('phiTorSep', 'rTorSep', 'rSaarelmaSep', 'separatrixRelativeChange',
                'separatrixRefinement', 'separatrixIErr')
_SHIFT_FIELDS = ('rhoTor', 'rhoSaarelma', 'xTor', 'xSaarelma')


def compute_flux_surface_endpoints(g, refinement=None):
    """Return finite axis and separatrix flux labels without endpoint metrics.

    The axis flux and radii are zero. Separatrix integrals are limits of
    closed-core area integrals at p=1-delta, delta=1e-3/2**arange(6).
    For a regular X point the leading terms are L+a*delta*log(delta)+b*delta.
    The combination I(delta)-4*I(delta/2)+4*I(delta/4) eliminates both terms;
    it also applies to a smooth boundary, where a=0. Success requires agreement
    of adjacent extrapolation windows and of successive doubled contour grids
    to 1e-4 relative in both phiTor and rSaarelma**2. This is a numerical
    convergence indicator, not a bound on errors in the supplied equilibrium.
    Degenerate X points or unresolved topology can fail the convergence check.
    On failure separatrix values are NaN; inspect separatrixIErr/errorId.
    No cache is read or written. Refinement has the direct-geometry convention.
    """
    result = dict(phiTorAxis=0.0, rTorAxis=0.0, rSaarelmaAxis=0.0,
                  phiTorSep=np.nan, rTorSep=np.nan, rSaarelmaSep=np.nan,
                  separatrixRelativeChange=np.nan, separatrixRefinement=np.nan,
                  separatrixIErr=1, separatrixErrorId='SeparatrixNotConverged')
    reference = _radial_reference(g)
    result.update(reference)
    axis = compute_flux_surface_geometry(g, g['rmaxis'], g['zmaxis'], refinement)
    factor = int(axis['refinement'])
    levels = 1-1e-3/2.0**np.arange(6)
    omp = _outboard_flux_map(g, g['zmaxis'], factor)
    if omp is None:
        result['separatrixErrorId'] = 'NoOmpSeparatrix'
        return result
    radii = np.array([_outboard_radius_and_gradient(g, p, omp)[0] for p in levels])
    previous = None
    for _ in range(3):
        geo = compute_flux_surface_geometry(g, radii, g['zmaxis'], factor)
        integrals = np.column_stack((geo['phiTor'], geo['rSaarelma']**2))
        candidates = []
        for j in range(len(levels)-3):
            values = integrals[j:j+4]
            if np.any(geo['iErr'][j:j+4]) or np.any(~np.isfinite(values)):
                continue
            left = values[0]-4*values[1]+4*values[2]
            right = values[1]-4*values[2]+4*values[3]
            if np.any(right <= values[-1]) or np.any(np.diff(values, axis=0) <= 0):
                continue
            change = float(np.max(abs(right-left)/right))
            candidates.append((change, right))
        if candidates:
            change, estimate = min(candidates, key=lambda item: item[0])
            if previous is not None:
                change = max(change, previous[0], float(np.max(abs(estimate-previous[1])/estimate)))
                result['separatrixRelativeChange'] = change
                if change <= 1e-4:
                    result.update(phiTorSep=float(estimate[0]),
                                  rTorSep=float(np.sqrt(estimate[0]/(np.pi*reference['b0Reference']))),
                                  rSaarelmaSep=float(np.sqrt(estimate[1])),
                                  separatrixRefinement=factor, separatrixIErr=0, separatrixErrorId='')
                    return result
            previous = (min(candidates, key=lambda item: item[0])[0], estimate)
        else:
            previous = None
        result['separatrixRefinement'] = factor
        factor *= 2
    return result


def _add_edge_labels(geo, table):
    """Use independently converged edge radii for normalization and offsets."""
    for name in _EDGE_FIELDS:
        geo[name] = np.full(np.shape(geo['psiN']), table[name])
    geo['separatrixErrorId'] = np.full(np.shape(geo['psiN']), table['separatrixErrorId'], dtype=object)
    geo['rhoTor'] = geo['rTor']/table['rTorSep']
    geo['rhoSaarelma'] = geo['rSaarelma']/table['rSaarelmaSep']
    geo['xTor'] = geo['rTor']-table['rTorSep']
    geo['xSaarelma'] = geo['rSaarelma']-table['rSaarelmaSep']
    return geo


def _radial_reference(g):
    """Use the vacuum toroidal field at the magnetic-axis major radius."""
    for name in ('rmaxis', 'rzero', 'bcentr'):
        value = np.asarray(g[name])
        if value.ndim or value.dtype.kind not in 'iuf' or not np.isfinite(value):
            raise ValueError('rmaxis, rzero and bcentr must be finite real scalars')
    if g['rmaxis'] <= 0 or g['rzero'] <= 0 or g['bcentr'] == 0:
        raise ValueError('reference radii must be positive and bcentr nonzero')
    pn, fpol = np.asarray(g['pn']), np.asarray(g['fpol'])
    if (pn.ndim != 1 or fpol.shape != pn.shape or pn.size < 2
            or pn.dtype.kind not in 'iuf' or fpol.dtype.kind not in 'iuf'
            or not np.all(np.isfinite(pn)) or not np.all(np.isfinite(fpol))
            or pn[0] != 0 or pn[-1] != 1 or np.any(np.diff(pn) <= 0)
            or not (np.all(fpol > 0) or np.all(fpol < 0))):
        raise ValueError('pn must span 0 to 1 and fpol must have one finite nonzero sign')
    b0 = abs(float(g['bcentr'])*float(g['rzero'])/float(g['rmaxis']))
    if not np.isfinite(b0) or b0 <= 0:
        raise ValueError('the vacuum reference field must be finite and nonzero')
    return {'b0Reference': b0, 'r0Reference': float(g['rmaxis']),
            'toroidalFieldSign': float(np.sign(fpol[0]))}


def _geometry_arrays(shape, refinement, z_omp, reference, x_definition):
    """Initialize physical values as unavailable, retaining coordinate metadata."""
    geo = {name: np.full(shape, np.nan) for name in _GEOMETRY_FIELDS}
    geo.update(refinement=np.full(shape, refinement, dtype=int),
               zOMP=np.full(shape, z_omp), xDefinition=np.full(shape, x_definition, dtype=object),
               iErr=np.ones(shape, dtype=int), errorId=np.full(shape, '', dtype=object),
               contourR=np.empty(shape, dtype=object), contourZ=np.empty(shape, dtype=object))
    for name in _REFERENCE_FIELDS:
        geo[name] = np.full(shape, reference[name])
    for name, value in _RADIUS_DEFINITIONS.items():
        geo[name] = np.full(shape, value, dtype=object)
    for i in range(geo['psiN'].size):
        geo['contourR'].flat[i] = np.empty(0)
        geo['contourZ'].flat[i] = np.empty(0)
    return geo


def _flux_contour_generator(g, refinement):
    """Share a refined bicubic flux grid between contour queries."""
    from contourpy import contour_generator

    r_fine = np.linspace(g['R'][0], g['R'][-1], refinement*len(g['R']))
    z_fine = np.linspace(g['Z'][0], g['Z'][-1], refinement*len(g['Z']))
    psi_grid = np.empty((z_fine.size, r_fine.size))
    for iz, height in enumerate(z_fine):
        psi_grid[iz] = calc_psiN(g, r_fine, np.full(r_fine.shape, height))
    generator = contour_generator(x=r_fine, y=z_fine, z=psi_grid, name='serial', line_type='Separate')
    return generator, np.hypot(r_fine[1]-r_fine[0], z_fine[1]-z_fine[0])


def _radial_triangle_integrals(g, a, b, c, fpol):
    """Nine-point Gauss quadrature of |F|/R and 1/R on oriented triangles.

    Map the unit square by a+u*(b-a)+(1-u)*v*(c-a). Its Jacobian is
    twice the signed triangle area times (1-u). Three Gauss points in
    each direction integrate polynomials through total degree four.
    """
    signed_area = ((b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])
                   - (c[:, 0]-a[:, 0])*(b[:, 1]-a[:, 1]))/2
    values = np.zeros((len(a), 2))
    nodes, weights = np.polynomial.legendre.leggauss(3)
    nodes, weights = (nodes+1)/2, weights/2
    for i, j in np.ndindex(3, 3):
        u, v = nodes[i], nodes[j]
        weight = 2*weights[i]*weights[j]*(1-u)
        points = a + u*(b-a) + (1-u)*v*(c-a)
        pn = calc_psiN(g, points[:, 0], points[:, 1])
        if np.any(~np.isfinite(pn)) or np.any(points[:, 0] <= 0):
            return np.full_like(values, np.nan)
        # A common bounded extension of F outside the core cancels between
        # overlapping signed triangles of a non-star-shaped contour.
        values[:, 0] += weight*fpol(np.clip(pn, 0, 1))/points[:, 0]
        values[:, 1] += weight/points[:, 0]
    return values*signed_area[:, None]


def _enclosed_radial_integrals(g, contour, fpol):
    """Integrate the entire enclosed area, including the unsampled axis region.

    Oriented triangles join the axis to every polygon edge. For concave,
    non-star-shaped surfaces, outside overlaps cancel by their signs; no
    assumption that the axis sees every boundary point is required. Each
    triangle is refined adaptively. Convergence compares the sum of absolute
    local error estimates with the signed integral, including both accepted
    and still-active triangles. Local acceptance is tightened when signed
    contributions cancel.
    """
    invalid = (np.nan, np.nan, 'InvalidRadialIntegral')
    if np.any(contour[:, 0] <= 0):
        return invalid
    b, c = contour[:-1].copy(), contour[1:].copy()
    a = np.tile([g['rmaxis'], g['zmaxis']], (len(b), 1))
    signed_area = np.sum((b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])
                         - (c[:, 0]-a[:, 0])*(b[:, 1]-a[:, 1]))/2
    if signed_area < 0:
        b, c = c, b
    coarse = _radial_triangle_integrals(g, a, b, c, fpol)
    total_coarse = np.sum(coarse, axis=0)
    if np.any(~np.isfinite(coarse)) or np.any(total_coarse <= 0):
        return invalid
    cancellation = np.max(np.sum(abs(coarse), axis=0)/total_coarse)
    relative_tolerance = 1e-6
    tolerance = 0.5*relative_tolerance/max(1.0, cancellation)
    total = np.zeros(2)
    error_estimate = np.zeros(2)
    for depth in range(8):
        if len(a) > 250000:
            break
        ab, bc, ca = (a+b)/2, (b+c)/2, (c+a)/2
        child_a = np.concatenate((a, ab, ca, ab))
        child_b = np.concatenate((ab, b, bc, bc))
        child_c = np.concatenate((ca, bc, c, ca))
        children = _radial_triangle_integrals(g, child_a, child_b, child_c, fpol)
        if np.any(~np.isfinite(children)):
            return invalid
        fine = children.reshape(4, len(a), 2).sum(axis=0)
        error = abs(fine-coarse)
        estimate = total + fine.sum(axis=0)
        estimated_error = error_estimate + error.sum(axis=0)
        if (np.all(np.isfinite(estimate)) and np.all(estimate > 0)
                and np.all(estimated_error <= relative_tolerance*estimate)):
            return float(estimate[0]), float(estimate[1]), ''
        accepted = np.all(
            error <= tolerance*np.maximum(abs(fine), np.finfo(float).tiny), axis=1)
        total += fine[accepted].sum(axis=0)
        error_estimate += error[accepted].sum(axis=0)
        if np.all(accepted):
            break
        unresolved = np.tile(~accepted, 4)
        a, b, c = child_a[unresolved], child_b[unresolved], child_c[unresolved]
        coarse = children[unresolved]
    return np.nan, np.nan, 'RadialIntegralNotConverged'


# Compute the R-Z area and toroidal volume of core flux surfaces.
def compute_flux_surface_geometry(g, R, Z, refinement=None, z_omp=None):
    """Return geometry arrays for paired R, Z points on closed core surfaces.

    R and Z must have matching shapes, or one may be scalar. Each result
    field has that shape; scalar inputs return scalar fields. z_omp selects
    the plane defining x=R_out(psiN,z_omp)-R_out(1,z_omp); it defaults to
    the magnetic-axis height. A failed point has iErr=1, a short errorId,
    NaN geometry, and empty contour arrays. phiTor is positive enclosed
    total toroidal flux (Wb). rTor=sqrt(phiTor/(pi*B0)), using the vacuum
    field B0=abs(bcentr*rzero/rmaxis). rSaarelma is defined by
    rSaarelma**2=rmaxis/pi*integral(dR*dZ/R). Both integrals include the
    entire core. Their coordinate derivatives transform Vprime, the
    squared-gradient averages and their products from the OMP label.
    """
    try:
        r = np.asarray(R)
        z = np.asarray(Z)
    except (TypeError, ValueError) as exc:
        raise ValueError('R and Z must be real numeric arrays') from exc
    if r.size == 0 or z.size == 0 or r.dtype.kind not in 'iuf' or z.dtype.kind not in 'iuf':
        raise ValueError('R and Z must be real numeric arrays')
    r = r.astype(float, copy=False)
    z = z.astype(float, copy=False)
    if r.ndim == 0 and z.ndim != 0:
        r = np.full(z.shape, float(r))
    elif z.ndim == 0 and r.ndim != 0:
        z = np.full(r.shape, float(z))
    elif r.shape != z.shape:
        raise ValueError('R and Z must have matching shapes, or one must be scalar')

    required = {'R', 'Z', 'psirz', 'mw', 'mh', 'dR', 'dZ', 'rmaxis',
                'zmaxis', 'ssimag', 'ssibry', 'ip_sign', 'psi_bicub_coeffs_inv',
                'pn', 'fpol', 'rzero', 'bcentr'}
    if not isinstance(g, dict) or not required.issubset(g):
        raise ValueError('g must be a postprocessed gfile')
    reference = _radial_reference(g)
    fpol = PchipInterpolator(g['pn'], np.abs(g['fpol']), extrapolate=False)
    r_grid = np.asarray(g['R'])
    z_grid = np.asarray(g['Z'])
    if (r_grid.ndim != 1 or z_grid.ndim != 1 or r_grid.size < 2
            or z_grid.size < 2 or np.shape(g['psirz']) != (r_grid.size, z_grid.size)
            or not np.all(np.isfinite(r_grid)) or not np.all(np.isfinite(z_grid))
            or not np.all(np.diff(r_grid) > 0) or not np.all(np.diff(z_grid) > 0)
            or np.size(g['ssimag']) != 1 or np.size(g['ssibry']) != 1
            or g['ssimag'] == g['ssibry']):
        raise ValueError('g must have a valid postprocessed flux grid')
    if z_omp is None:
        z_omp = float(g['zmaxis'])
    if not np.isscalar(z_omp) or not np.isfinite(z_omp) or not z_grid[0] <= z_omp <= z_grid[-1]:
        raise ValueError('z_omp must be a finite height inside the gfile grid')

    # Match the MATLAB sampling rule while allowing an explicit factor.
    nr, nz = r_grid.size, z_grid.size
    if refinement is None:
        refinement = max(1, int(np.ceil(256/max(nr, nz))))
        r_extent = r_grid[-1] - r_grid[0]
        z_extent = z_grid[-1] - z_grid[0]
        while max(r_extent/(refinement*nr - 1), z_extent/(refinement*nz - 1)) >= 0.05:
            refinement += 1
    elif (isinstance(refinement, (bool, np.bool_))
            or not isinstance(refinement, (int, float, np.integer, np.floating))
            or not np.isfinite(refinement) or refinement < 1
            or refinement != int(refinement)):
        raise ValueError('refinement must be a positive integer')
    refinement = int(refinement)

    shape = r.shape
    n_points = r.size
    geo = _geometry_arrays(shape, refinement, z_omp, reference, 'R_out(psiN,zOMP) - R_out(1,zOMP)')

    # Interpolate only finite points. calc_psiN marks off-grid values NaN.
    r_points = r.reshape(-1)
    z_points = z.reshape(-1)
    finite = np.isfinite(r_points) & np.isfinite(z_points)
    psi_n = np.full(n_points, np.nan)
    if np.any(finite):
        psi_n[finite] = calc_psiN(g, r_points[finite], z_points[finite])
    geo['psiN'] = psi_n.reshape(shape)
    outside_grid = finite & ~np.isfinite(psi_n)
    axis = finite & ~outside_grid & (r_points == g['rmaxis']) & (z_points == g['zmaxis'])
    interior = finite & ~outside_grid & ~axis & (psi_n > 0) & (psi_n < 1)
    omp = _outboard_flux_map(g, z_omp, refinement) if np.any(interior | axis) else None

    # The refined psiN grid and contour generator are shared by all points.
    if np.any(interior):
        generator, grid_spacing = _flux_contour_generator(g, refinement)

    for i in range(n_points):
        if not finite[i]:
            geo['errorId'].flat[i] = 'InvalidPoint'
        elif outside_grid[i]:
            geo['errorId'].flat[i] = 'OutsideGrid'
        elif axis[i]:
            if omp is None:
                geo['errorId'].flat[i] = 'NoOmpSeparatrix'
                continue
            for name in ('phiTor', 'rTor', 'rSaarelma', 'dVdrTor', 'dVdrSaarelma',
                         'transportMetricRTor', 'transportMetricRSaarelma'):
                geo[name].flat[i] = 0.0
            geo['areaRZ'].flat[i] = 0.0
            geo['volume'].flat[i] = 0.0
            if z_omp == g['zmaxis']:
                geo['x'].flat[i] = r_points[i] - omp['r_sep']
                geo['dVdx'].flat[i] = 0.0
                geo['dpsiNdx'].flat[i] = 0.0
                geo['transportMetric'].flat[i] = 0.0
            geo['centroidR'].flat[i] = r_points[i]
            geo['contourR'].flat[i] = np.array([r_points[i]])
            geo['contourZ'].flat[i] = np.array([z_points[i]])
            geo['iErr'].flat[i] = 0
        elif not interior[i]:
            geo['errorId'].flat[i] = 'OutsideCore'
        else:
            contour, error_id = _core_flux_contour(
                generator, psi_n[i], r_points[i], z_points[i],
                g['rmaxis'], g['zmaxis'], grid_spacing)
            if error_id:
                geo['errorId'].flat[i] = error_id
                continue
            geometry = _flux_contour_area_volume(contour)
            if geometry is None:
                geo['errorId'].flat[i] = 'InvalidContour'
                continue
            area, volume, centroid_r = geometry
            if omp is None:
                geo['errorId'].flat[i] = 'NoOmpSeparatrix'
                continue
            r_omp, dpsi_dx = _outboard_radius_and_gradient(g, psi_n[i], omp)
            if not np.isfinite(r_omp):
                geo['errorId'].flat[i] = 'NoOmpIntersection'
                continue
            if not np.isfinite(dpsi_dx) or dpsi_dx <= 0 or r_omp >= omp['r_sep']:
                geo['errorId'].flat[i] = 'InvalidOmpMap'
                continue
            segment_length = np.hypot(np.diff(contour[:, 0]), np.diff(contour[:, 1]))
            nonzero = segment_length > 0
            if not np.any(nonzero):
                geo['errorId'].flat[i] = 'InvalidContour'
                continue
            r_mid = (contour[:-1, 0] + contour[1:, 0])[nonzero]/2
            z_mid = (contour[:-1, 1] + contour[1:, 1])[nonzero]/2
            segment_length = segment_length[nonzero]
            derivs = calc_psi_derivs(g, r_mid, z_mid)
            grad_psi_n = np.hypot(derivs['dpsidr'], derivs['dpsidz'])/abs(g['ssibry'] - g['ssimag'])
            if np.any(~np.isfinite(grad_psi_n) | (grad_psi_n <= 0)):
                geo['errorId'].flat[i] = 'InvalidFluxGradient'
                continue
            integral_inverse = np.sum(r_mid*segment_length/grad_psi_n)
            integral_direct = np.sum(r_mid*segment_length*grad_psi_n)
            dv_dx = 2*np.pi*dpsi_dx*integral_inverse
            grad_x_sq_avg = integral_direct/(dpsi_dx**2*integral_inverse)
            transport_metric = 2*np.pi*integral_direct/dpsi_dx
            if not np.all(np.isfinite([dv_dx, grad_x_sq_avg, transport_metric])) or min(dv_dx, grad_x_sq_avg, transport_metric) <= 0:
                geo['errorId'].flat[i] = 'InvalidFluxGradient'
                continue
            # Enclosed-area integrals set the absolute radii. Boundary
            # integrals supply their slopes without an axis extrapolation.
            phi_tor, inverse_r_area, error_id = _enclosed_radial_integrals(g, contour, fpol)
            if error_id:
                geo['errorId'].flat[i] = error_id
                continue
            r_tor = np.sqrt(phi_tor/(np.pi*reference['b0Reference']))
            r_saarelma = np.sqrt(reference['r0Reference']*inverse_r_area/np.pi)
            integral_toroidal = np.sum(segment_length/(r_mid*grad_psi_n))
            dphi = float(fpol(psi_n[i]))*integral_toroidal
            dr_tor_dx = dphi*dpsi_dx/(2*np.pi*reference['b0Reference']*r_tor)
            dr_saarelma_dx = reference['r0Reference']*integral_toroidal*dpsi_dx/(2*np.pi*r_saarelma)
            radial_values = (r_tor, r_saarelma, dphi, dr_tor_dx, dr_saarelma_dx)
            if not np.all(np.isfinite(radial_values)) or min(radial_values) <= 0:
                geo['errorId'].flat[i] = 'InvalidRadialMap'
                continue
            radial = dict(phiTor=phi_tor, rTor=r_tor, rSaarelma=r_saarelma,
                          dPhiTorDpsiN=dphi, drTorDx=dr_tor_dx, drSaarelmaDx=dr_saarelma_dx,
                          dVdrTor=dv_dx/dr_tor_dx, dVdrSaarelma=dv_dx/dr_saarelma_dx,
                          gradRTorSqAvg=grad_x_sq_avg*dr_tor_dx**2,
                          gradRSaarelmaSqAvg=grad_x_sq_avg*dr_saarelma_dx**2,
                          transportMetricRTor=transport_metric*dr_tor_dx,
                          transportMetricRSaarelma=transport_metric*dr_saarelma_dx)
            for name, value in radial.items():
                geo[name].flat[i] = value
            geo['x'].flat[i] = r_omp - omp['r_sep']
            geo['areaRZ'].flat[i] = area
            geo['volume'].flat[i] = volume
            geo['dVdx'].flat[i] = dv_dx
            geo['gradXSqAvg'].flat[i] = grad_x_sq_avg
            geo['dpsiNdx'].flat[i] = dpsi_dx
            geo['transportMetric'].flat[i] = transport_metric
            geo['centroidR'].flat[i] = centroid_r
            geo['contourR'].flat[i] = contour[:, 0]
            geo['contourZ'].flat[i] = contour[:, 1]
            geo['iErr'].flat[i] = 0

    if shape == ():
        return {name: value.item() for name, value in geo.items()}
    return geo


def _bisect_flux_radius(g, psi_n, z_value, r_left, r_right):
    """Resolve a bracketed outward crossing without a SciPy dependency."""
    for _ in range(45):
        r_mid = (r_left + r_right)/2
        if calc_psiN(g, r_mid, z_value) < psi_n:
            r_left = r_mid
        else:
            r_right = r_mid
    return (r_left + r_right)/2


def _outboard_flux_map(g, z_omp, refinement):
    """Find the first outward psiN=1 crossing on a horizontal line."""
    r_line = np.linspace(g['rmaxis'], g['R'][-1], max(256, refinement*len(g['R'])))
    psi_line = calc_psiN(g, r_line, z_omp)
    crossings = np.flatnonzero((psi_line[:-1] < 1) & (psi_line[1:] >= 1))
    if not crossings.size:
        return None
    i_sep = int(crossings[0])
    r_sep = _bisect_flux_radius(g, 1.0, z_omp, r_line[i_sep], r_line[i_sep + 1])
    return {'z': z_omp, 'r_line': r_line, 'psi_line': psi_line, 'i_sep': i_sep, 'r_sep': r_sep}


def _outboard_radius_and_gradient(g, psi_n, omp):
    """Return the outboard radius and dpsiN/dR at an interior level."""
    p = omp['psi_line'][:omp['i_sep'] + 2]
    crossings = np.flatnonzero((p[:-1] <= psi_n) & (p[1:] >= psi_n))
    if not crossings.size:
        return np.nan, np.nan
    i_cross = int(crossings[-1])
    r_line = omp['r_line']
    radius = _bisect_flux_radius(g, psi_n, omp['z'], r_line[i_cross], r_line[i_cross + 1])
    derivs = calc_psi_derivs(g, radius, omp['z'])
    derivative = g['ip_sign']*derivs['dpsidr']/(g['ssibry'] - g['ssimag'])
    return float(radius), float(derivative)


def _geometry_flux_hash(g):
    """Identify geometry, toroidal-field profile and vacuum reference inputs."""
    digest = hashlib.sha256()
    for name in ('psirz', 'ssimag', 'ssibry', 'rmaxis', 'zmaxis', 'R', 'Z', 'ip_sign',
                 'pn', 'fpol', 'rzero', 'bcentr'):
        values = np.asarray(g[name], dtype=np.float64)
        digest.update(np.asarray(values.shape, dtype=np.int64).tobytes())
        digest.update(values.tobytes())
    return digest.hexdigest()


def _geometry_levels(psi_n_levels):
    if psi_n_levels is None:
        psi_n_levels = np.r_[np.linspace(0.02, 0.9, 24), 1 - np.logspace(-1, -4, 20)]
    levels = np.asarray(psi_n_levels, dtype=float)
    if levels.ndim != 1 or levels.size < 2 or not np.all(np.isfinite(levels)) or np.any((levels <= 0) | (levels >= 1)):
        raise ValueError('psi_n_levels must contain at least two finite interior levels')
    return np.unique(levels)


def _geometry_table_matches(table, g, refinement, levels):
    required = {'version', 'requestedRefinement', 'requestedPsiNLevels', 'sourceHash',
                'psiN', 'x', 'areaRZ', 'volume', 'dVdx', 'gradXSqAvg',
                'dpsiNdx', 'transportMetric', 'centroidR', 'contourR', 'contourZ',
                'zOMP', 'zSampling', 'xDefinition', 'refinement'}
    required.update(_RADIAL_FIELDS + _REFERENCE_FIELDS + _EDGE_FIELDS + _SHIFT_FIELDS + ('separatrixErrorId',) + tuple(_RADIUS_DEFINITIONS))
    return (isinstance(table, dict) and required.issubset(table)
            and table['version'] == 4 and table['requestedRefinement'] == refinement
            and np.array_equal(table['requestedPsiNLevels'], levels)
            and table['sourceHash'] == _geometry_flux_hash(g)
            and len(table['psiN']) >= 2 and np.all(np.diff(table['psiN']) > 0))


def _load_geometry_cache(g, refinement, levels):
    """Read the optional numeric sidecar; malformed or stale files are ignored."""
    filename = g.get('filename')
    if not filename:
        return None
    path = Path(str(filename) + '.geometry.npz')
    if not path.is_file():
        return None
    try:
        with np.load(path, allow_pickle=False) as data:
            offsets = data['contourOffsets']
            names = _GEOMETRY_FIELDS + _SHIFT_FIELDS + ('dVdxFromVolume',)
            table = {name: data[name] for name in names}
            table.update(version=int(data['version']),
                         requestedRefinement=None if int(data['requestedRefinement']) < 0 else int(data['requestedRefinement']),
                         requestedPsiNLevels=data['requestedPsiNLevels'],
                         sourceHash=str(data['sourceHash'].item()), refinement=int(data['refinement']),
                         zSampling=float(data['zSampling']), zOMP=0.0,
                         xDefinition='R_out(psiN,Z=0) - R_out(1,Z=0)')
            table.update({name: float(data[name]) for name in _REFERENCE_FIELDS + _EDGE_FIELDS})
            table['separatrixErrorId'] = str(data['separatrixErrorId'].item())
            table.update(_RADIUS_DEFINITIONS)
            table['contourR'] = [data['contourR'][offsets[i]:offsets[i + 1]] for i in range(len(offsets) - 1)]
            table['contourZ'] = [data['contourZ'][offsets[i]:offsets[i + 1]] for i in range(len(offsets) - 1)]
            table['nRequested'] = len(table['requestedPsiNLevels'])
            table['nComputed'] = len(table['psiN'])
        if _geometry_table_matches(table, g, refinement, levels):
            return table
    except (OSError, ValueError, KeyError, IndexError):
        pass
    return None


def _save_geometry_cache(g, table):
    """Persist geometry only for the unchanged gfile read from this path."""
    filename = g.get('filename')
    path = Path(str(filename) + '.geometry.npz') if filename else None
    if path is None or not Path(filename).is_file() or g.get('source_flux_hash') != table['sourceHash']:
        return
    source_stat = Path(filename).stat()
    if (source_stat.st_mtime_ns, source_stat.st_size) != g.get('source_file_stat'):
        return
    lengths = [len(contour) for contour in table['contourR']]
    offsets = np.r_[0, np.cumsum(lengths)]
    fields = _GEOMETRY_FIELDS + _REFERENCE_FIELDS + _EDGE_FIELDS + _SHIFT_FIELDS + ('separatrixErrorId', 'dVdxFromVolume')
    arrays = {name: table[name] for name in fields}
    arrays.update(version=table['version'], refinement=table['refinement'],
                  requestedRefinement=-1 if table['requestedRefinement'] is None else table['requestedRefinement'],
                  requestedPsiNLevels=table['requestedPsiNLevels'], sourceHash=table['sourceHash'],
                  zSampling=table['zSampling'], contourOffsets=offsets,
                  contourR=np.concatenate(table['contourR']), contourZ=np.concatenate(table['contourZ']))
    try:
        np.savez_compressed(path, **arrays)
    except OSError as exc:
        print(f'Info: Could not save gfile geometry cache {path}: {exc}', file=sys.stderr)


def postprocess_gfile_geometry(g, make_plots=False, refinement=None, psi_n_levels=None):
    """Add or reuse a version-4 core geometry table, with x defined at Z=0.

    Includes phiTor, rTor, rSaarelma, their derivatives, volume derivatives,
    squared-gradient averages and transport products. Enclosed integrals
    include the axis region. Separatrix radii come from compute_flux_surface_endpoints,
    independently of the sampled interval. rhoTor/rhoSaarelma divide by those
    radii; xTor/xSaarelma subtract them. Check separatrixIErr before using these
    fields. Older caches are rebuilt; the original x remains the OMP label.
    """
    if not isinstance(g, dict) or not {'R', 'Z', 'rmaxis', 'zmaxis', 'psi_bicub_coeffs_inv'}.issubset(g):
        raise ValueError('g must be a postprocessed gfile')
    if not g['Z'][0] <= 0 <= g['Z'][-1]:
        raise ValueError('the gfile grid must include Z=0')
    levels = _geometry_levels(psi_n_levels)
    if refinement is not None and (isinstance(refinement, (bool, np.bool_))
                                   or not isinstance(refinement, (int, float, np.integer, np.floating))
                                   or not np.isfinite(refinement) or refinement < 1
                                   or refinement != int(refinement)):
        raise ValueError('refinement must be a positive integer')
    if refinement is not None:
        refinement = int(refinement)
    table = g.get('fluxSurfaceGeometry')
    if not _geometry_table_matches(table, g, refinement, levels):
        table = _load_geometry_cache(g, refinement, levels)
    if table is not None and _geometry_table_matches(table, g, refinement, levels):
        g['fluxSurfaceGeometry'] = table
        if make_plots:
            plot_flux_surface_geometry(g)
        return g

    # Select flux levels on the outboard line through the magnetic axis.
    r_line = np.linspace(g['rmaxis'], g['R'][-1], max(512, 2*len(g['R'])))
    psi_line = calc_psiN(g, r_line, g['zmaxis'])
    crossings = np.flatnonzero((psi_line[:-1] < 1) & (psi_line[1:] >= 1))
    if not crossings.size:
        raise ValueError('no outboard separatrix crossing was found at the axis height')
    i_sep = int(crossings[0])
    radii = []
    for level in levels:
        p = psi_line[:i_sep + 2]
        matches = np.flatnonzero((p[:-1] <= level) & (p[1:] >= level))
        if matches.size:
            i = int(matches[0])
            radii.append(_bisect_flux_radius(g, level, g['zmaxis'], r_line[i], r_line[i + 1]))
    if len(radii) < 2:
        raise ValueError('too few requested core levels intersect the axis-height line')

    # Contours determine area and volume; their Z=0 intersections define x.
    geo = compute_flux_surface_geometry(g, np.asarray(radii), g['zmaxis'], refinement, z_omp=0.0)
    good = geo['iErr'] == 0
    if np.count_nonzero(good) < 2:
        raise ValueError('too few levels have closed-core geometry at Z=0')
    names = _GEOMETRY_FIELDS
    table = {name: np.asarray(geo[name][good], dtype=float) for name in names}
    if any(np.any(np.diff(table[name]) <= 0) for name in ('x', 'volume', 'phiTor', 'rSaarelma')):
        raise ValueError('x, volume or a flux radius is not monotonic; adjust refinement or levels')
    table.update(version=4, requestedRefinement=refinement, requestedPsiNLevels=levels,
                 sourceHash=_geometry_flux_hash(g), refinement=int(geo['refinement'][0]),
                 zSampling=float(g['zmaxis']), zOMP=0.0,
                 xDefinition='R_out(psiN,Z=0) - R_out(1,Z=0)',
                 contourR=list(geo['contourR'][good]), contourZ=list(geo['contourZ'][good]),
                 nRequested=len(levels), nComputed=int(np.count_nonzero(good)))
    table.update({name: float(geo[name][good][0]) for name in _REFERENCE_FIELDS})
    table.update(_RADIUS_DEFINITIONS)
    edge = compute_flux_surface_endpoints(g, table['refinement'])
    table.update({name: edge[name] for name in _EDGE_FIELDS + ('separatrixErrorId',)})
    if edge['separatrixIErr'] == 0 and (table['rTorSep'] <= table['rTor'][-1] or table['rSaarelmaSep'] <= table['rSaarelma'][-1]):
        table.update(phiTorSep=np.nan, rTorSep=np.nan, rSaarelmaSep=np.nan,
                     separatrixIErr=1, separatrixErrorId='SeparatrixInsideTable')
    table['rhoTor'] = table['rTor']/table['rTorSep']
    table['rhoSaarelma'] = table['rSaarelma']/table['rSaarelmaSep']
    table['xTor'] = table['rTor']-table['rTorSep']
    table['xSaarelma'] = table['rSaarelma']-table['rSaarelmaSep']
    if table['separatrixIErr']:
        print('WARNING: Separatrix normalization unavailable: '+table['separatrixErrorId'], file=sys.stderr)
    table['dVdxFromVolume'] = np.gradient(table['volume'], table['x'])
    if table['nComputed'] < table['nRequested']:
        print(f"WARNING: Retained {table['nComputed']} of {table['nRequested']} requested geometry levels", file=sys.stderr)
    g['fluxSurfaceGeometry'] = table
    _save_geometry_cache(g, table)
    if make_plots:
        plot_flux_surface_geometry(g)
    return g


def _validated_geometry_table(g):
    """Reject obsolete tables and changes in raw equilibrium inputs."""
    table = g.get('fluxSurfaceGeometry') if isinstance(g, dict) else None
    required = set(_GEOMETRY_FIELDS + _REFERENCE_FIELDS + _EDGE_FIELDS + _SHIFT_FIELDS + ('separatrixErrorId',)) | set(_RADIUS_DEFINITIONS)
    required |= {'version', 'sourceHash', 'contourR', 'contourZ', 'refinement', 'zOMP', 'xDefinition'}
    if not isinstance(table, dict) or not required.issubset(table) or table['version'] != 4:
        raise ValueError('rebuild the geometry table with postprocess_gfile_geometry')
    if table['sourceHash'] != _geometry_flux_hash(g):
        raise ValueError('stale geometry table: equilibrium inputs changed; run postprocess_gfile_geometry again')
    p = np.asarray(table['psiN'])
    if (p.ndim != 1 or len(p) < 2 or np.any(~np.isfinite(p)) or np.any(np.diff(p) <= 0)
            or np.any((p <= 0) | (p >= 1))):
        raise ValueError('the table must contain ordered interior flux surfaces')
    for name in _GEOMETRY_FIELDS:
        values = np.asarray(table[name])
        if values.shape != p.shape or values.dtype.kind not in 'iuf' or not np.all(np.isfinite(values)):
            raise ValueError(f'invalid geometry samples for {name}')
    for name in ('dVdx', 'dpsiNdx', 'transportMetric', 'phiTor', 'rTor', 'rSaarelma',
                 'dPhiTorDpsiN', 'drTorDx', 'drSaarelmaDx'):
        if np.any(np.asarray(table[name]) <= 0):
            raise ValueError(f'nonpositive geometry samples for {name}')
    for name in ('x', 'phiTor', 'rSaarelma'):
        if np.any(np.diff(table[name]) <= 0):
            raise ValueError(f'nonmonotonic radial mapping for {name}')
    if any(np.ndim(table[name]) or not np.isfinite(table[name]) or table[name] <= 0
           for name in ('b0Reference', 'r0Reference')):
        raise ValueError('invalid geometry reference field or radius')
    if table['separatrixIErr'] not in (0, 1):
        raise ValueError('invalid separatrix status')
    if table['separatrixIErr'] == 0 and any(not np.isfinite(table[name]) or table[name] <= 0 for name in ('phiTorSep', 'rTorSep', 'rSaarelmaSep')):
        raise ValueError('invalid separatrix normalization')
    if any(len(table[name]) != len(p) for name in ('contourR', 'contourZ')):
        raise ValueError('the cached contours are incomplete')
    return table


def _lookup_flux_surface_table(g, psi_n, table=None):
    """Interpolate coordinate values and their derivatives consistently.

    Hermite maps use the physical boundary-integral slopes at table nodes.
    Vp=dV/dp and Kp=Vp*<|grad p|^2>, with p=psiN, are interpolated once,
    then transformed to each radial coordinate. No extrapolation is used.
    """
    from scipy.interpolate import CubicHermiteSpline

    p = np.asarray(psi_n)
    if p.size == 0 or p.dtype.kind not in 'iuf':
        raise ValueError('psi_n must be a nonempty real numeric array')
    p = p.astype(float, copy=False)
    if table is None:
        table = _validated_geometry_table(g)
    geo = _geometry_arrays(p.shape, table['refinement'], table['zOMP'], table, table['xDefinition'])
    geo['psiN'] = p.copy()
    valid = np.isfinite(p) & (p > table['psiN'][0]) & (p < table['psiN'][-1])
    geo['errorId'][~np.isfinite(p)] = 'InvalidPoint'
    geo['errorId'][np.isfinite(p) & ~valid] = 'OutsideTable'
    if not np.any(valid):
        return _add_edge_labels(geo, table)
    nodes = table['psiN']
    x_map = CubicHermiteSpline(nodes, table['x'], 1/table['dpsiNdx'], extrapolate=False)
    flux_map = CubicHermiteSpline(nodes, table['phiTor'], table['dPhiTorDpsiN'], extrapolate=False)
    square_slopes = 2*table['rSaarelma']*table['drSaarelmaDx']/table['dpsiNdx']
    square_map = CubicHermiteSpline(nodes, table['rSaarelma']**2, square_slopes, extrapolate=False)
    q = p[valid]
    x, dxdp = x_map(q), x_map(q, 1)
    phi, dphi = flux_map(q), flux_map(q, 1)
    square, dsquare = square_map(q), square_map(q, 1)
    vp = PchipInterpolator(nodes, table['dVdx']/table['dpsiNdx'], extrapolate=False)(q)
    kp = PchipInterpolator(nodes, table['transportMetric']*table['dpsiNdx'], extrapolate=False)(q)
    values = {name: PchipInterpolator(nodes, table[name], extrapolate=False)(q)
              for name in ('areaRZ', 'volume', 'centroidR')}
    good = np.isfinite(x)
    for value in (dxdp, phi, dphi, square, dsquare, vp, kp, *values.values()):
        good &= np.isfinite(value) & (value > 0)
    with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
        r_tor = np.sqrt(phi/(np.pi*table['b0Reference']))
        r_saarelma = np.sqrt(square)
        dr_tor_dp = dphi/(2*np.pi*table['b0Reference']*r_tor)
        dr_saarelma_dp = dsquare/(2*r_saarelma)
        values.update(x=x, phiTor=phi, dPhiTorDpsiN=dphi, rTor=r_tor, rSaarelma=r_saarelma,
                      dpsiNdx=1/dxdp, drTorDx=dr_tor_dp/dxdp, drSaarelmaDx=dr_saarelma_dp/dxdp,
                      dVdx=vp/dxdp, transportMetric=kp*dxdp,
                      dVdrTor=vp/dr_tor_dp, dVdrSaarelma=vp/dr_saarelma_dp,
                      transportMetricRTor=kp*dr_tor_dp, transportMetricRSaarelma=kp*dr_saarelma_dp)
        values['gradXSqAvg'] = values['transportMetric']/values['dVdx']
        values['gradRTorSqAvg'] = values['transportMetricRTor']/values['dVdrTor']
        values['gradRSaarelmaSqAvg'] = values['transportMetricRSaarelma']/values['dVdrSaarelma']
    for name, value in values.items():
        good &= np.isfinite(value)
        if name != 'x':
            good &= value > 0
    indices = np.flatnonzero(valid)
    geo['errorId'].flat[indices[~good]] = 'InvalidInterpolation'
    for name, value in values.items():
        geo[name].flat[indices[good]] = value[good]
    geo['iErr'].flat[indices[good]] = 0
    return _add_edge_labels(geo, table)


def _scalar_geometry(geo):
    """Keep scalar calls scalar while preserving array-query shapes."""
    if geo['psiN'].shape == ():
        return {name: value.item() for name, value in geo.items()}
    return geo


def lookup_flux_surface_geometry(g, R, Z):
    """Return cached radii and metrics for paired spatial points.

    R and Z must have matching shapes, or one may be scalar. Only the
    closed-core branch strictly inside the sampled flux interval is supported.
    Ambiguous polygon containment triggers a query-level contour branch check.
    Physical outputs are NaN on failure; inspect iErr and errorId. Incomplete
    or stale tables raise ValueError. No cache is written by a lookup.
    """
    table = _validated_geometry_table(g)
    r, z = np.asarray(R), np.asarray(Z)
    if r.size == 0 or z.size == 0 or r.dtype.kind not in 'iuf' or z.dtype.kind not in 'iuf':
        raise ValueError('R and Z must be nonempty real numeric arrays')
    if r.ndim and z.ndim and r.shape != z.shape:
        raise ValueError('R and Z must have matching shapes, or one must be scalar')
    r, z = np.broadcast_arrays(r.astype(float), z.astype(float))
    finite = np.isfinite(r) & np.isfinite(z)
    p = np.full(r.shape, np.nan)
    if np.any(finite):
        p[finite] = calc_psiN(g, r[finite], z[finite])
    geo = _lookup_flux_surface_table(g, p, table)
    generator = None
    for i in range(r.size):
        error_id = ''
        if not finite.flat[i]:
            error_id = 'InvalidPoint'
        elif not np.isfinite(p.flat[i]):
            error_id = 'OutsideGrid'
        elif geo['iErr'].flat[i] == 0:
            level, rv, zv = p.flat[i], r.flat[i], z.flat[i]
            inner = np.searchsorted(table['psiN'], level, side='left')-1
            outer = np.searchsorted(table['psiN'], level, side='right')
            outer_contour = np.column_stack((table['contourR'][outer], table['contourZ'][outer]))
            inner_contour = np.column_stack((table['contourR'][inner], table['contourZ'][inner]))
            if not _point_inside_flux_contour(rv, zv, outer_contour) or _point_inside_flux_contour(rv, zv, inner_contour):
                if generator is None:
                    generator, spacing = _flux_contour_generator(g, table['refinement'])
                _, error_id = _core_flux_contour(generator, level, rv, zv, g['rmaxis'], g['zmaxis'], spacing)
        if error_id:
            for name in _GEOMETRY_FIELDS + _SHIFT_FIELDS:
                if name != 'psiN':
                    geo[name].flat[i] = np.nan
            geo['iErr'].flat[i] = 1
            geo['errorId'].flat[i] = error_id
    return _scalar_geometry(geo)


def _select_flux_surface_labels(geo):
    """Keep labels, their derivatives, reference metadata and query status."""
    fields = ('psiN', 'x', 'phiTor', 'rTor', 'rSaarelma', 'dpsiNdx',
              'dPhiTorDpsiN', 'drTorDx', 'drSaarelmaDx', 'zOMP',
              'xDefinition', 'iErr', 'errorId', 'separatrixErrorId') + _EDGE_FIELDS + _SHIFT_FIELDS + _REFERENCE_FIELDS + tuple(_RADIUS_DEFINITIONS)
    return {name: geo[name] for name in fields}


def lookup_flux_surface_labels(g, psi_n):
    """Map psiN to closed-core x, phiTor, rTor, rSaarelma and derivatives.

    Build g with postprocess_gfile_geometry first. Scalar input returns scalar
    fields; array inputs retain their shape. phiTor is a positive magnitude in
    Wb; x and both radii are in m. No normalization to the last table sample
    is applied. Interior queries must be strictly inside the sampled interval.
    Exact psi_n=0 and 1 additionally return endpoint labels, with unavailable
    derivatives left NaN. At the axis x is only defined if zOMP=zmaxis.
    Check separatrixIErr for normalized/shifted labels even when iErr=0.
    A flux-only query assumes the core branch; use calc_flux_surface_labels
    when spatial measurements require a branch check.
    """
    table = _validated_geometry_table(g)
    geo = _lookup_flux_surface_table(g, psi_n, table)
    axis, edge = geo['psiN'] == 0, geo['psiN'] == 1
    for name in ('phiTor', 'rTor', 'rSaarelma'):
        geo[name][axis] = 0
        if table['separatrixIErr'] == 0:
            geo[name][edge] = table[name+'Sep']
    geo['iErr'][axis] = 0
    geo['errorId'][axis] = ''
    if np.any(axis) and table['zOMP'] == g['zmaxis']:
        omp = _outboard_flux_map(g, table['zOMP'], table['refinement'])
        geo['x'][axis] = g['rmaxis']-omp['r_sep']
    if table['separatrixIErr'] == 0:
        geo['x'][edge] = 0
        geo['iErr'][edge] = 0
        geo['errorId'][edge] = ''
    else:
        geo['errorId'][edge] = table['separatrixErrorId']
    return _select_flux_surface_labels(_scalar_geometry(_add_edge_labels(geo, table)))


def calc_flux_surface_labels(g, R, Z):
    """Map paired spatial points to the same fields as lookup_flux_surface_labels.

    Supports scalar expansion and checks the closed-core branch. Inspect iErr
    and errorId before using values. Geometry comes from the existing table;
    ambiguous branch checks extract a contour without recomputing integrals.
    """
    return _select_flux_surface_labels(lookup_flux_surface_geometry(g, R, Z))


def plot_flux_surface_geometry(g):
    """Plot cached profiles and core contours with the gfile limiter."""
    import matplotlib.pyplot as plt

    table = g['fluxSurfaceGeometry']
    fig, axes = plt.subplots(2, 4, figsize=(15, 7), constrained_layout=True)
    profiles = (('psiN', 'x', 'x (m)'), ('x', 'areaRZ', 'R-Z area (m²)'),
                ('x', 'volume', 'V (m³)'), ('x', 'dVdx', 'dV/dx (m²)'),
                ('x', 'gradXSqAvg', '<|grad x|²>'),
                ('x', 'transportMetric', "V' <|grad x|²> (m²)"),
                ('x', 'dpsiNdx', 'dpsiN/dx (m⁻¹)'), ('x', 'centroidR', 'R centroid (m)'))
    for ax, (abscissa, ordinate, label) in zip(axes.flat, profiles):
        ax.plot(table[abscissa], table[ordinate], '.-')
        ax.set(xlabel=abscissa, ylabel=label)
        ax.grid(True)
    axes[0, 3].plot(table['x'], table['dVdxFromVolume'], '--', label='Slope of V(x)')
    axes[0, 3].legend()
    fig_contours, ax = plt.subplots()
    colors = plt.get_cmap('viridis')(np.linspace(0, 1, len(table['psiN'])))
    for radius, height, color in zip(table['contourR'], table['contourZ'], colors):
        ax.plot(radius, height, color=color)
    lim = np.asarray(g.get('lim', []))
    if lim.ndim == 2 and lim.shape[0] == 2:
        valid = np.isfinite(lim).all(axis=0) & (lim[0] > 0)
        ax.plot(lim[0, valid], lim[1, valid], 'k-', linewidth=1.5)
    ax.plot(g['rmaxis'], g['zmaxis'], 'ko')
    ax.axhline(0, color='k', linestyle=':')
    ax.set(xlabel='R (m)', ylabel='Z (m)', title='Sampled closed-core contours and limiter')
    ax.set_aspect('equal')
    ax.grid(True)
    return fig, fig_contours


def _core_flux_contour(generator, psi_n, R, Z, r_axis, z_axis, grid_spacing):
    """Select the nearest contour and require a closed loop around the axis."""
    contours = generator.lines(float(psi_n))
    if not contours:
        return None, 'NoContour'

    best_contour = None
    best_distance = np.inf
    for contour in contours:
        if len(contour) < 2 or not np.all(np.isfinite(contour)):
            continue
        distance = _point_to_flux_contour_distance(R, Z, contour)
        if distance < best_distance:
            best_contour = contour
            best_distance = distance
    if best_contour is None or best_distance > 0.25*grid_spacing:
        return None, 'NoMatchingContour'
    gap = np.hypot(*(best_contour[0] - best_contour[-1]))
    if len(best_contour) < 4 or gap > 1e-6*grid_spacing:
        return None, 'OpenContour'

    best_contour = best_contour.copy()
    best_contour[-1] = best_contour[0]
    if not _point_inside_flux_contour(r_axis, z_axis, best_contour):
        return None, 'WrongBranch'
    return best_contour, ''


def _point_to_flux_contour_distance(R, Z, contour):
    """Shortest distance from a point to the contour's line segments."""
    start = contour[:-1]
    segments = np.diff(contour, axis=0)
    lengths_squared = np.sum(segments**2, axis=1)
    projection = (R - start[:, 0])*segments[:, 0] + (Z - start[:, 1])*segments[:, 1]
    fraction = np.divide(projection, lengths_squared, out=np.zeros_like(projection),
                         where=lengths_squared > 0)
    closest = start + np.clip(fraction, 0, 1)[:, None]*segments
    return float(np.min(np.hypot(R - closest[:, 0], Z - closest[:, 1])))


def _point_inside_flux_contour(R, Z, contour):
    """Use ray crossings to test whether the magnetic axis lies inside."""
    r0, z0 = contour[:-1].T
    r1, z1 = contour[1:].T
    crosses = (z0 > Z) != (z1 > Z)
    r_cross = r0[crosses] + (Z - z0[crosses])*(r1[crosses] - r0[crosses])/(z1[crosses] - z0[crosses])
    return bool(np.count_nonzero(r_cross > R) % 2)


def _flux_contour_area_volume(contour):
    """Shoelace area and radial first moment give the volume of revolution."""
    r0, z0 = contour[:-1].T
    r1, z1 = contour[1:].T
    cross_products = r0*z1 - r1*z0
    signed_area = np.sum(cross_products)/2
    if signed_area == 0 or not np.isfinite(signed_area):
        return None
    area = abs(signed_area)
    centroid_r = np.sum((r0 + r1)*cross_products)/(6*signed_area)
    if not np.isfinite(centroid_r) or centroid_r <= 0:
        return None
    return float(area), float(2*np.pi*area*centroid_r), float(centroid_r)


# -------------------------------------------------------------------------------------------------------------------------
# Get psi at a point from a gfile
# psi = -sign(Ip)*psirz(R,Z), where psirz is the value in the gfile
# Evaluate signed poloidal flux from a postprocessed gfile.
def calc_psi(g,R,Z,inds=None):
    
    if inds is None:
        inds = _calc_interpolation_inds(g,R,Z)        
            
    ir = inds['ir']
    iz = inds['iz']
    dr = (R - g['R'][ir])/g['dR']
    dz = (Z - g['Z'][iz])/g['dZ']
    
    c = g['psi_bicub_coeffs_inv']

    psi = g['ip_sign']*(
              c['c00'][ir,iz]          + c['c10'][ir,iz]*dr          + c['c20'][ir,iz]*dr*dr          + c['c30'][ir,iz]*dr*dr*dr 
            + c['c01'][ir,iz]*dz       + c['c11'][ir,iz]*dr*dz       + c['c21'][ir,iz]*dr*dr*dz       + c['c31'][ir,iz]*dr*dr*dr*dz
            + c['c02'][ir,iz]*dz*dz    + c['c12'][ir,iz]*dr*dz*dz    + c['c22'][ir,iz]*dr*dr*dz*dz    + c['c32'][ir,iz]*dr*dr*dr*dz*dz 
            + c['c03'][ir,iz]*dz*dz*dz + c['c13'][ir,iz]*dr*dz*dz*dz + c['c23'][ir,iz]*dr*dr*dz*dz*dz + c['c33'][ir,iz]*dr*dr*dr*dz*dz*dz)

    psi = np.where(inds['ierr'] == True, np.nan, psi)
    return psi

# -------------------------------------------------------------------------------------------------------------------------
# Get psi derivatives at a point from a gfile
# derivatives computed from psi = -sign(Ip)*psirz(R,Z), where psirz is the value in the gfile
# Evaluate bicubic psi derivatives used for Bpol interpolation.
def calc_psi_derivs(g,R,Z,inds=None):
    
    if inds is None:
        inds = _calc_interpolation_inds(g,R,Z)
            
    ir = inds['ir']
    iz = inds['iz']
    dr = (R - g['R'][ir])/g['dR']
    dz = (Z - g['Z'][iz])/g['dZ']
    
    c = g['psi_bicub_coeffs_inv']
    
    dpsidr = g['ip_sign']*(
               c['c10'][ir,iz]          + 2*c['c20'][ir,iz]*dr          + 3*c['c30'][ir,iz]*dr*dr    
             + c['c11'][ir,iz]*dz       + 2*c['c21'][ir,iz]*dr*dz       + 3*c['c31'][ir,iz]*dr*dr*dz 
             + c['c12'][ir,iz]*dz*dz    + 2*c['c22'][ir,iz]*dr*dz*dz    + 3*c['c32'][ir,iz]*dr*dr*dz*dz 
             + c['c13'][ir,iz]*dz*dz*dz + 2*c['c23'][ir,iz]*dr*dz*dz*dz + 3*c['c33'][ir,iz]*dr*dr*dz*dz*dz)/g['dR']    

    dpsidz = g['ip_sign']*(
                 c['c01'][ir,iz]       +   c['c11'][ir,iz]*dr       +   c['c21'][ir,iz]*dr*dr       +   c['c31'][ir,iz]*dr*dr*dr    
             + 2*c['c02'][ir,iz]*dz    + 2*c['c12'][ir,iz]*dr*dz    + 2*c['c22'][ir,iz]*dr*dr*dz    + 2*c['c32'][ir,iz]*dr*dr*dr*dz    
             + 3*c['c03'][ir,iz]*dz*dz + 3*c['c13'][ir,iz]*dr*dz*dz + 3*c['c23'][ir,iz]*dr*dr*dz*dz + 3*c['c33'][ir,iz]*dr*dr*dr*dz*dz)/g['dZ']    
    
#    if R.size == 1:
#        dpsidr = np.array([dpsidr])
#        dpsidz = np.array([dpsidz])
#        
#    dpsidr[inds['ierr']] = np.nan
#    dpsidz[inds['ierr']] = np.nan
    

    dpsidr = np.where(inds['ierr'] == True, np.nan, dpsidr)
    dpsidz = np.where(inds['ierr'] == True, np.nan, dpsidz)
    return {'dpsidr':dpsidr,'dpsidz':dpsidz}

# -------------------------------------------------------------------------------------------------------------------------
#
# Reads a gfile and adds additional quantities for psi and
# bfield interpolation
# Use readg_g3d_simple if you just want the gfile contents
# JDL
# Read a gfile and add machine parameters and field interpolation quantities.
def readg_g3d(filename):

    g = readg_g3d_simple(filename)
    g = postprocess_gfile(g)
    g['filename'] = str(filename)
    g['source_flux_hash'] = _geometry_flux_hash(g)
    source_stat = Path(filename).stat()
    g['source_file_stat'] = (source_stat.st_mtime_ns, source_stat.st_size)
    _warn_if_gfile_psi_may_be_wb(g, filename)
    
    return g


# Report a substantial 2*pi discrepancy without changing the gfile flux.
def _warn_if_gfile_psi_may_be_wb(g, filename):
    diagnostic = g.get('psi_units_diagnostic', {})
    if not diagnostic.get('available') or not diagnostic.get('suspect_wb'):
        return

    print(f'WARNING: gfile {filename}: psirz may be in Wb rather than Wb/rad.', file=sys.stderr)
    print(
        f"  Outboard LCFS (R,Z) = ({diagnostic['r']:.6g}, {diagnostic['z']:.6g}) m; "
        f"|Ip|-based Bpol estimate = {diagnostic['bpol_estimate']:.6g} T.",
        file=sys.stderr,
    )
    print(
        f"  Gfile gradient gives Bpol = {diagnostic['bpol_wb_per_rad']:.6g} T as Wb/rad, "
        f"or {diagnostic['bpol_wb']:.6g} T as Wb.",
        file=sys.stderr,
    )
    print(
        '  No flux conversion was applied; derived B fields assume Wb/rad. '
        'Verify the source convention. If Wb is confirmed, call '
        'g = correct_gfile_wb_to_wb_per_radian(g).',
        file=sys.stderr,
    )


def calc_gfile_machine_parameters(g):
    """Return boundary shape, axis fields and plasma current in metres, tesla and MA.

    Boundary extrema define aminor=(Rmax-Rmin)/2, Rgeo=(Rmax+Rmin)/2,
    Zgeo=(Zmax+Zmin)/2 and kappa=(Zmax-Zmin)/(2*aminor). triUpper and
    triLower use R at the upper/lower Z extrema; delta is their mean.
    These are boundary shape parameters, not a Miller fit. epsilon=aminor/Rgeo.
    rmaxis and zmaxis identify the magnetic axis. b0Axis=bcentr*rzero/rmaxis
    is the vacuum reference field there; bTorAxis=F(axis)/rmaxis is the
    equilibrium toroidal field including the plasma contribution. ipMA is
    cpasma/1e6. Fields and current retain their gfile signs. Missing boundary
    or reference data give NaN.
    """
    names = ('Rmin', 'Rmax', 'Zmin', 'Zmax', 'aminor', 'Rgeo', 'Zgeo',
             'kappa', 'epsilon', 'triUpper', 'triLower', 'delta',
             'rmaxis', 'zmaxis', 'b0Axis', 'bTorAxis', 'ipMA')
    machine = dict.fromkeys(names, np.nan)
    machine['rmaxis'] = float(g['rmaxis'])
    machine['zmaxis'] = float(g['zmaxis'])

    # The header field is referenced to rzero; F(0) includes plasma currents.
    r_axis = machine['rmaxis']
    if np.isfinite(r_axis) and r_axis > 0:
        machine['b0Axis'] = float(g.get('bcentr', np.nan)*g.get('rzero', np.nan)/r_axis)
        fpol = np.asarray(g.get('fpol', []))
        if fpol.size:
            machine['bTorAxis'] = float(fpol.flat[0]/r_axis)
    current = np.asarray(g.get('cpasma', []))
    if current.size == 1:
        machine['ipMA'] = float(current.item()/1e6)

    # Boundary columns are points; the two rows contain R and Z. Shape
    # parameters come from these points, independently of the flux grid.
    boundary = np.asarray(g.get('bdry', []), dtype=float)
    if (boundary.ndim == 2 and boundary.shape[0] == 2
            and boundary.shape[1] >= 3 and np.all(np.isfinite(boundary))):
        r, z = boundary
        rmin, rmax = float(r.min()), float(r.max())
        zmin, zmax = float(z.min()), float(z.max())
        if rmin > 0 and rmax > rmin and zmax > zmin:
            a, rgeo = (rmax-rmin)/2, (rmax+rmin)/2
            upper, lower = (rgeo-r[np.argmax(z)])/a, (rgeo-r[np.argmin(z)])/a
            machine.update(Rmin=rmin, Rmax=rmax, Zmin=zmin, Zmax=zmax,
                           aminor=a, Rgeo=rgeo, Zgeo=(zmax+zmin)/2,
                           kappa=(zmax-zmin)/(2*a), epsilon=a/rgeo,
                           triUpper=float(upper), triLower=float(lower), delta=float((upper+lower)/2))
    return machine


# Add derived gfile quantities needed for psi and bfield interpolation.
def postprocess_gfile(g):
    # A changed flux grid or axis invalidates any attached surface table.
    g.pop('fluxSurfaceGeometry', None)
    g.update(calc_gfile_machine_parameters(g))
    nR = g['mw']
    nZ = g['mh']

    g['dR'] = np.array(g['xdim']/(nR - 1))
    g['dZ'] = np.array(g['zdim']/(nZ - 1))
    g['R'] = np.array([g['rgrid1'] + g['dR']*i for i in range(nR)])
    g['Z'] = np.array([g['zmid'] - 0.5*g['zdim'] + g['dZ']*i for i in range(nZ)])
    g['pn'] = np.array([i/(nR-1) for i in range(nR)])

    if g['cpasma'] == [] or abs(g['cpasma']) < 1e-6:
        g['ip_sign'] = 1
    else:
        g['ip_sign'] = -np.sign(g['cpasma'])

    # Match MATLAB's PCHIP interpolation of the tabulated F profile.
    g['fpol_pp'] = PchipInterpolator(g['pn'],g['fpol'],extrapolate=True)
    g.pop('fpol_coeffs', None)
    g['psi_bicub_coeffs_inv'] = _get_psi_bicub_coeffs_inv(g)
    # Compare possible raw flux units after interpolation coefficients are available.
    g['psi_units_diagnostic'] = diagnose_gfile_psi_units(g)
    
    return g


# Convert a confirmed Wb-based gfile to the Wb/rad convention used below.
def correct_gfile_wb_to_wb_per_radian(g):
    """Return a postprocessed Wb/rad copy of a gfile known to use Wb."""
    if 'two_pi_corrected' in g:
        raise ValueError('This gfile has already been marked as two_pi_corrected')

    # The grid, header fluxes, and flux derivatives must be converted together.
    if np.shape(g['psirz']) != (g['mw'], g['mh']):
        raise ValueError('Gfile flux grid has an unexpected shape')
    if any(np.size(g[field]) != g['mw'] for field in ('ffprim', 'pprime')):
        raise ValueError('Gfile derivative profiles have unexpected sizes')
    if any(np.size(g[field]) != 1 for field in ('ssimag', 'ssibry')) or g['ssimag'] == g['ssibry']:
        raise ValueError('Gfile axis and boundary flux values must be distinct scalars')
    if any(not np.all(np.isfinite(g[field])) for field in ('psirz', 'ssimag', 'ssibry', 'ffprim', 'pprime')):
        raise ValueError('Gfile flux values and derivative profiles must be finite')

    corrected = copy.deepcopy(g)
    if 'psi_bicub_coeffs_inv' not in corrected:
        corrected = postprocess_gfile(corrected)
    diagnostic = diagnose_gfile_psi_units(corrected)
    if not diagnostic['available']:
        print(f"WARNING: Could not check gfile flux units before conversion: {diagnostic['reason']}. Converting anyway.", file=sys.stderr)
    elif diagnostic['inferred_units'] == 'wb-per-rad':
        print('WARNING: Bpol diagnostic favors Wb/rad over Wb; converting anyway as requested.', file=sys.stderr)

    # Divide flux values by 2*pi and multiply derivatives with respect to flux.
    two_pi = 2.0*np.pi
    for field in ('psirz', 'ssimag', 'ssibry'):
        corrected[field] = corrected[field]/two_pi
    for field in ('ffprim', 'pprime'):
        corrected[field] = corrected[field]*two_pi
    corrected['two_pi_corrected'] = True

    # Refresh interpolation coefficients and the diagnostic for the new units.
    return postprocess_gfile(corrected)


# Refine the R,Z resolution of an in-memory gfile by interpolation.
def refine_gfile(g, fac=2):
    if fac < 1:
        raise ValueError('refinement factor must be at least 1')

    gNew = copy.deepcopy(g)
    gNew['mw'] = (g['mw'] - 1)*fac + 1
    gNew['mh'] = (g['mh'] - 1)*fac + 1

    nR = gNew['mw']
    nZ = gNew['mh']
    gNew['dR'] = np.array(gNew['xdim']/(nR - 1))
    gNew['dZ'] = np.array(gNew['zdim']/(nZ - 1))
    gNew['R'] = np.array([gNew['rgrid1'] + gNew['dR']*i for i in range(nR)])
    gNew['Z'] = np.array([gNew['zmid'] - 0.5*gNew['zdim'] + gNew['dZ']*i for i in range(nZ)])

    if gNew['cpasma'] == [] or abs(gNew['cpasma']) < 1e-6:
        gNew['ip_sign'] = 1
    else:
        gNew['ip_sign'] = -np.sign(gNew['cpasma'])

    gNew['psirz'] = np.empty((nR, nZ))
    for i, zval in enumerate(gNew['Z']):
        gNew['psirz'][:, i] = gNew['ip_sign']*calc_psi(
            g,
            gNew['R'],
            zval*np.ones_like(gNew['R']),
        )

    x_old = np.arange(g['mw'])
    x_new = np.linspace(0, g['mw'] - 1, nR)
    for field in ['fpol', 'pres', 'ffprim', 'pprime', 'qpsi']:
        if field in g and np.asarray(g[field]).size > 0:
            gNew[field] = np.interp(x_new, x_old, np.asarray(g[field]))

    return postprocess_gfile(gNew)


# Write gfile numeric arrays in fixed-width GEQDSK format.
def _write_gfile_values(fid, vals):
    vals = np.asarray(vals).reshape(-1, order='F')
    for i in range(0, vals.size, 5):
        fid.write(''.join([f'{v:16.9e}' for v in vals[i:i+5]]) + '\n')


# Check that required gfile fields contain only finite numeric values.
def _validate_gfile_finite(g):
    fields = [
        'xdim', 'zdim', 'rzero', 'rgrid1', 'zmid',
        'rmaxis', 'zmaxis', 'ssimag', 'ssibry', 'bcentr', 'cpasma',
        'fpol', 'pres', 'ffprim', 'pprime', 'psirz', 'qpsi',
        'bdry', 'lim',
    ]
    for field in fields:
        values = np.asarray(g[field], dtype=float)
        n_nonfinite = np.count_nonzero(~np.isfinite(values))
        if n_nonfinite:
            raise ValueError(
                f'{field} contains {n_nonfinite} nonfinite value(s)'
            )


# Write an in-memory gfile dictionary to GEQDSK format.
def write_gfile(g, filename):
    _validate_gfile_finite(g)

    xdum = 0.0
    line0 = g.get('line0', '')
    txt = line0[:29]
    header = f'{txt:<48}{0:4d}{g["mw"]:4d}{g["mh"]:4d}'

    if np.asarray(g['lim']).shape != (2, g['limitr']):
        raise ValueError('lim shape and limitr do not match')
    if np.asarray(g['bdry']).shape != (2, g['nbdry']):
        raise ValueError('bdry shape and nbdry do not match')

    with open(filename, 'w') as fid:
        fid.write(header + '\n')
        _write_gfile_values(fid, [g['xdim'], g['zdim'], g['rzero'], g['rgrid1'], g['zmid']])
        _write_gfile_values(fid, [g['rmaxis'], g['zmaxis'], g['ssimag'], g['ssibry'], g['bcentr']])
        _write_gfile_values(fid, [g['cpasma'], g['ssimag'], xdum, g['rmaxis'], xdum])
        _write_gfile_values(fid, [g['zmaxis'], xdum, g['ssibry'], xdum, xdum])
        _write_gfile_values(fid, g['fpol'])
        _write_gfile_values(fid, g['pres'])
        _write_gfile_values(fid, g['ffprim'])
        _write_gfile_values(fid, g['pprime'])
        _write_gfile_values(fid, g['psirz'])
        _write_gfile_values(fid, g['qpsi'])
        fid.write(f'{g["nbdry"]:5d}{g["limitr"]:5d}\n')
        _write_gfile_values(fid, g['bdry'])
        _write_gfile_values(fid, g['lim'])

    return filename


# Double the R,Z resolution of a gfile on disk.
def double_gfile_resolution(gfile_name, output_file):
    print(f'Reading {gfile_name}')
    g = readg_g3d(gfile_name)
    print(f'Input resolution: nr={g["mw"]}, nz={g["mh"]}')

    gNew = refine_gfile(g, fac=2)
    print(f'Output resolution: nr={gNew["mw"]}, nz={gNew["mh"]}')
    print(f'Writing {output_file}')
    write_gfile(gNew, output_file)

    return output_file


# Command-line entry point for double_gfile_resolution.
def double_gfile_resolution_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Double the R and Z resolution of an EFIT gfile/geqdsk.'
    )
    parser.add_argument('gfile', help='Input EFIT gfile/geqdsk path')
    parser.add_argument(
        'output',
        help='Output EFIT gfile/geqdsk path',
    )

    args = parser.parse_args(argv)
    double_gfile_resolution(args.gfile, args.output)
    return 0


# Write the gfile limiter as an OGR vessel file in mm.
def write_gfile_vessel_ogr(gfile_name, output_file='vvfile.ogr'):
    print(f'Reading {gfile_name}')
    g = readg_g3d_simple(gfile_name)

    lim = np.asarray(g['lim'])
    if lim.size == 0:
        raise ValueError(f'No limiter data found in {gfile_name}')
    if lim.shape[0] != 2:
        raise ValueError('Expected limiter data with shape (2, nlim)')

    poly = {'r': lim[0, :], 'z': lim[1, :]}
    poly = close_ogr_polygon(poly, block_id=1, verbose=True)
    lim = np.vstack((poly['r'], poly['z']))

    print(f'Limiter points: nlim={lim.shape[1]}')
    print(f'Writing {output_file}')
    with open(output_file, 'w') as fid:
        for rlim, zlim in lim.T:
            fid.write(f'{rlim*1000.0:16.8e} {zlim*1000.0:16.8e}\n')

    return output_file


# Command-line entry point for gfile_vessel.
def gfile_vessel_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Write vvfile.ogr limiter coordinates from an EFIT gfile/geqdsk.'
    )
    parser.add_argument('gfile', help='Input EFIT gfile/geqdsk path')
    parser.add_argument(
        '-o', '--output',
        default='vvfile.ogr',
        help='Output OGR vessel file path (default: vvfile.ogr)',
    )

    args = parser.parse_args(argv)
    write_gfile_vessel_ogr(args.gfile, args.output)
    return 0


GFILE_PSI_UNITS = ('wb-per-rad', 'wb')
_EQU_NUMBER_RE = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?")


# Normalize supported strings for gfile psi units.
def normalize_gfile_psi_units(value):
    aliases = {
        'wb-per-rad': 'wb-per-rad',
        'wb/rad': 'wb-per-rad',
        'wb': 'wb',
    }
    normalized = aliases.get(str(value).strip().lower())
    if normalized is None:
        raise ValueError("psi units must be 'wb-per-rad' or 'wb'")
    return normalized


# Return the multiplier for converting between supported psi units.
def _psi_unit_factor(source_units, target_units):
    source_units = normalize_gfile_psi_units(source_units)
    target_units = normalize_gfile_psi_units(target_units)
    source_to_wb = 2.0*np.pi if source_units == 'wb-per-rad' else 1.0
    target_to_wb = 2.0*np.pi if target_units == 'wb-per-rad' else 1.0
    return source_to_wb/target_to_wb


# Read a fixed number of whitespace-separated values from a text block.
def _read_free_values(lines, iline, count, dtype=float):
    values = []
    while len(values) < count and iline < len(lines):
        values.extend(lines[iline].split())
        iline += 1
    if len(values) < count:
        raise ValueError(f'Expected {count} values, found {len(values)}')
    return np.asarray(values[:count], dtype=dtype), iline


# Read a SOLPS rzpsi.dat file into R, Z, and psi arrays.
def read_rzpsi_dat(filename):
    with open(filename, 'r') as fid:
        lines = fid.readlines()

    # Find named rzpsi sections without assuming fixed blank-line spacing.
    def find_marker(pattern, start=0):
        marker_re = re.compile(pattern, re.IGNORECASE)
        for iline in range(start, len(lines)):
            if marker_re.search(lines[iline]):
                return iline
        raise ValueError(f'Could not find marker {pattern!r} in {filename}')

    iline = 0
    while iline < len(lines) and not lines[iline].strip():
        iline += 1
    if iline == len(lines):
        raise ValueError(f'{filename}: empty rzpsi.dat file')

    dims = lines[iline].split()
    if len(dims) < 2:
        raise ValueError(f'{filename}: could not read rzpsi dimensions')
    nR, nZ = int(dims[0]), int(dims[1])

    r_marker = find_marker(r'^\s*\$r\b', iline + 1)
    nr_line = find_marker(r'^\s*nr\s*=', r_marker + 1)
    match = _EQU_NUMBER_RE.search(lines[nr_line])
    if match is None:
        raise ValueError(f'{filename}: could not read nr')
    nR0 = int(match.group(0))
    if nR != nR0:
        raise ValueError(f'readrzpsi: inconsistent specification of nR: {nR}, {nR0}')
    r, iline = _read_free_values(lines, nr_line + 1, nR)

    z_marker = find_marker(r'^\s*\$z\b', iline)
    nz_line = find_marker(r'^\s*nz\s*=', z_marker + 1)
    match = _EQU_NUMBER_RE.search(lines[nz_line])
    if match is None:
        raise ValueError(f'{filename}: could not read nz')
    nZ0 = int(match.group(0))
    if nZ != nZ0:
        raise ValueError(f'readrzpsi: inconsistent specification of nZ: {nZ}, {nZ0}')
    z, iline = _read_free_values(lines, nz_line + 1, nZ)

    psi_marker = find_marker(r'^\s*\$psi\b', iline)
    psi, iline = _read_free_values(lines, psi_marker + 1, nR*nZ)
    psi = np.reshape(psi, (nR, nZ), order='F')
    return r, z, psi


# Convert a Fortran-style floating-point token to a Python float.
def _parse_equ_float(value):
    return float(value.replace('D', 'E').replace('d', 'e'))


# Find a scalar assignment in a SOLPS/DG EQU file.
def _find_equ_scalar(lines, name):
    pattern = re.compile(rf"^\s*{name}\s*=\s*({_EQU_NUMBER_RE.pattern})", re.IGNORECASE)
    for iline, line in enumerate(lines):
        match = pattern.search(line)
        if match:
            return _parse_equ_float(match.group(1)), iline
    raise ValueError(f"Could not find EQU scalar {name!r}")


# Find the start line for a named EQU array block.
def _find_equ_marker(lines, start, pattern, description):
    marker_re = re.compile(pattern, re.IGNORECASE)
    for iline in range(start, len(lines)):
        if marker_re.search(lines[iline]):
            return iline
    raise ValueError(f"Could not find EQU {description} block")


# Read a fixed number of numeric values from a SOLPS/DG EQU block.
def _read_equ_values(lines, start, count, description):
    values = []
    iline = start
    while len(values) < count and iline < len(lines):
        values.extend(_parse_equ_float(value) for value in _EQU_NUMBER_RE.findall(lines[iline]))
        iline += 1
    if len(values) < count:
        raise ValueError(f"EQU {description} block ended after {len(values)} values, expected {count}")
    return np.asarray(values[:count]), iline


# Read a SOLPS/DG EQU file into rectangular-grid magnetic data.
def read_equ_file(filename):
    with open(filename, 'r') as fid:
        lines = fid.readlines()

    jm, jm_line = _find_equ_scalar(lines, 'jm')
    km, km_line = _find_equ_scalar(lines, 'km')
    psib, psib_line = _find_equ_scalar(lines, 'psib')
    btf, btf_line = _find_equ_scalar(lines, 'btf')
    rtf, rtf_line = _find_equ_scalar(lines, 'rtf')

    jm = int(jm)
    km = int(km)
    start = max(jm_line, km_line, psib_line, btf_line, rtf_line) + 1

    r_marker = _find_equ_marker(lines, start, r"^\s*r\s*\(", 'r')
    r, iline = _read_equ_values(lines, r_marker + 1, jm, 'r')

    z_marker = _find_equ_marker(lines, iline, r"^\s*z\s*\(", 'z')
    z, iline = _read_equ_values(lines, z_marker + 1, km, 'z')

    psi_marker = _find_equ_marker(lines, iline, r"^\s*\(*\s*psi\b", 'psi')
    psi_values, _ = _read_equ_values(lines, psi_marker + 1, jm*km, 'psi')
    psi = np.reshape(psi_values, (jm, km), order='F') + psib
    print(f'Read EQU psib = {psib:.16e} Wb/rad from {filename}')

    return {
        'jm': jm,
        'km': km,
        'psib': psib,
        'btf': btf,
        'rtf': rtf,
        'r': r,
        'z': z,
        'psi': psi,
    }


def prepare_equilibrium_from_equ(filename, axis_guess=None):
    """Prepare a SOLPS/DG EQU file for field and flux-surface calculations.

    Uses read_equ_file and the same bicubic interpolation as readg_g3d.
    axis_guess is an optional (R, Z) position in metres; the default is the
    radial grid midpoint at Z=0. The nearest grid extremum seeds the axis
    search. F=btf*rtf is constant because EQU has no F(psi) profile.
    Plasma current and boundary shape are not supplied. No file is written.

    g = prepare_equilibrium_from_equ('dg.equ')
    g = postprocess_gfile_geometry(g)
    """
    from scipy.optimize import minimize

    equ = read_equ_file(filename)
    r, z, psi = equ['r'], equ['z'], equ['psi']
    dr, dz = (r[-1]-r[0])/(len(r)-1), (z[-1]-z[0])/(len(z)-1)
    if (min(len(r), len(z)) < 3 or dr <= 0 or dz <= 0
            or not np.all(np.isfinite(r)) or not np.all(np.isfinite(z))
            or not np.all(np.isfinite(psi))
            or not np.allclose(r, np.linspace(r[0], r[-1], len(r)), rtol=0, atol=1e-3*dr)
            or not np.allclose(z, np.linspace(z[0], z[-1], len(z)), rtol=0, atol=1e-3*dz)):
        raise ValueError('EQU interpolation requires a finite, uniformly spaced R,Z grid')
    if not np.isfinite(equ['btf']*equ['rtf']) or equ['btf'] == 0 or equ['rtf'] <= 0:
        raise ValueError('EQU requires a nonzero reference field and positive reference radius')
    if axis_guess is None:
        axis_guess = ((r[0]+r[-1])/2, 0.0)
    axis_guess = np.asarray(axis_guess, dtype=float)
    if axis_guess.shape != (2,) or not np.all(np.isfinite(axis_guess)):
        raise ValueError('axis_guess must be a finite (R, Z) pair in metres')

    # An axis is a local flux extremum, whereas an X point is a saddle.
    # Select the grid extremum nearest the guess, allowing either flux sign.
    center = psi[1:-1, 1:-1]
    minimum, maximum = np.ones(center.shape, dtype=bool), np.ones(center.shape, dtype=bool)
    different = np.zeros(center.shape, dtype=bool)
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if i != 0 or j != 0:
                neighbor = psi[1+i:len(r)-1+i, 1+j:len(z)-1+j]
                minimum &= center <= neighbor
                maximum &= center >= neighbor
                different |= center != neighbor
    ir, iz = np.nonzero((minimum | maximum) & different)
    if not len(ir):
        raise ValueError('No interior flux extremum found in the EQU grid')
    k = np.argmin((r[ir+1]-axis_guess[0])**2+(z[iz+1]-axis_guess[1])**2)
    direction = 1.0 if minimum[ir[k], iz[k]] else -1.0
    ir, iz = ir[k]+1, iz[k]+1

    # The reader restores psib to the tabulated, boundary-relative flux.
    # Keep current unspecified; field orientation follows bfield_equ_bicub.
    g = dict(mw=len(r), mh=len(z), xdim=r[-1]-r[0], zdim=z[-1]-z[0],
             rgrid1=r[0], zmid=(z[0]+z[-1])/2, psirz=psi,
             rmaxis=r[ir], zmaxis=z[iz], ssimag=psi[ir, iz], ssibry=equ['psib'],
             rzero=equ['rtf'], bcentr=equ['btf'], cpasma=[],
             fpol=np.full(len(r), equ['btf']*equ['rtf']), equ_file=str(filename))
    g = postprocess_gfile(g)
    g['ip_sign'] = float(np.sign(equ['btf']))

    # Refine in grid-cell units within two cells of the selected extremum.
    # A signed flux minimum avoids convergence to a saddle of |grad psi|^2.
    origin = np.array([g['R'][ir], g['Z'][iz]])
    spacing = np.array([dr, dz])
    psi0 = psi[ir, iz]
    scale = np.max(abs(psi[ir-1:ir+2, iz-1:iz+2]-psi0))

    def axis_flux(u):
        point = origin+spacing*u
        if (np.any(abs(u) > 2) or point[0] <= r[0] or point[0] >= r[-1]
                or point[1] <= z[0] or point[1] >= z[-1]):
            return np.inf
        return direction*(float(g['ip_sign']*calc_psi(g, *point))-psi0)/scale

    result = minimize(axis_flux, np.zeros(2), method='Nelder-Mead',
                      options=dict(xatol=1e-9, fatol=1e-12, maxiter=500))
    u = result.x
    # Positive curvature in both directions confirms an O point, not a saddle.
    h = 0.01
    f0 = axis_flux(u)
    hrr = (axis_flux(u+[h, 0])-2*f0+axis_flux(u-[h, 0]))/h**2
    hzz = (axis_flux(u+[0, h])-2*f0+axis_flux(u-[0, h]))/h**2
    hrz = (axis_flux(u+[h, h])-axis_flux(u+[h, -h])
           - axis_flux(u+[-h, h])+axis_flux(u+[-h, -h]))/(4*h**2)
    if (not result.success or np.any(abs(u) >= 1.9)
            or not np.all(np.isfinite([f0, hrr, hzz, hrz]))
            or hrr <= 0 or hzz <= 0 or hrr*hzz <= hrz**2):
        raise ValueError('Could not locate a magnetic axis; supply axis_guess near the plasma core')
    g['rmaxis'], g['zmaxis'] = map(float, origin+spacing*u)
    g['ssimag'] = float(g['ip_sign']*calc_psi(g, g['rmaxis'], g['zmaxis']))
    if not np.isfinite(g['ssibry']) or g['ssimag'] == g['ssibry']:
        raise ValueError('EQU axis and separatrix fluxes must be finite and distinct')
    g.update(calc_gfile_machine_parameters(g))
    return g


# Keep legacy r/z boundary aliases in sync with bdry/lim arrays.
def _sync_gfile_boundary_aliases(g):
    if 'bdry' in g and np.asarray(g['bdry']).size:
        g['rbdry'] = np.asarray(g['bdry'])[0, :]
        g['zbdry'] = np.asarray(g['bdry'])[1, :]
    if 'lim' in g and np.asarray(g['lim']).size:
        g['rlim'] = np.asarray(g['lim'])[0, :]
        g['zlim'] = np.asarray(g['lim'])[1, :]
    return g


# Resize 1-D gfile profiles when the rectangular R grid changes.
def _resize_gfile_profiles(g, n_old, n_new):
    if n_old == n_new:
        return g

    x_new = np.linspace(0.0, 1.0, n_new)
    for field in ['fpol', 'pres', 'ffprim', 'pprime', 'qpsi']:
        values = np.asarray(g.get(field, []), dtype=float).reshape(-1)
        if values.size == 0:
            continue
        if values.size == n_new:
            g[field] = values
        else:
            field_x_old = np.linspace(0.0, 1.0, values.size)
            g[field] = np.interp(x_new, field_x_old, values)
    return g


# Replace the rectangular gfile flux grid and derived grid metadata.
def _update_gfile_grid(g, r, z, psi, source_psi_units, gfile_psi_units):
    r = np.asarray(r, dtype=float).reshape(-1)
    z = np.asarray(z, dtype=float).reshape(-1)
    psi = np.asarray(psi, dtype=float)
    if r.size < 2 or z.size < 2:
        raise ValueError('R and Z grids must each contain at least two points')
    if np.any(np.diff(r) <= 0.0) or np.any(np.diff(z) <= 0.0):
        raise ValueError('R and Z grids must be strictly increasing')
    if psi.shape != (r.size, z.size):
        raise ValueError('psi must have shape (len(r), len(z))')

    gNew = copy.deepcopy(g)
    n_old = int(gNew['mw'])
    gNew['mw'] = int(r.size)
    gNew['mh'] = int(z.size)
    gNew['xdim'] = float(r[-1] - r[0])
    gNew['zdim'] = float(z[-1] - z[0])
    gNew['rgrid1'] = float(r[0])
    gNew['zmid'] = float(0.5*(z[0] + z[-1]))
    gNew['psirz'] = psi*_psi_unit_factor(source_psi_units, gfile_psi_units)
    _resize_gfile_profiles(gNew, n_old, gNew['mw'])
    return postprocess_gfile(_sync_gfile_boundary_aliases(gNew))


# Update a gfile dictionary from a rzpsi.dat rectangular flux grid.
def update_gfile_from_rzpsi(g, rzpsi_file, rzpsi_psi_units='wb', gfile_psi_units='wb-per-rad'):
    r, z, psi = read_rzpsi_dat(rzpsi_file)
    return _update_gfile_grid(g, r, z, psi, rzpsi_psi_units, gfile_psi_units)


# Update a gfile dictionary from a SOLPS/DG EQU file.
def update_gfile_from_equ(g, equ_file, gfile_psi_units='wb-per-rad'):
    equ = read_equ_file(equ_file)
    gNew = _update_gfile_grid(
        g,
        equ['r'],
        equ['z'],
        equ['psi'],
        'wb-per-rad',
        gfile_psi_units,
    )
    gNew['rzero'] = float(equ['rtf'])
    gNew['bcentr'] = float(equ['btf'])
    gNew['ssibry'] = float(equ['psib'])*_psi_unit_factor('wb-per-rad', gfile_psi_units)
    return postprocess_gfile(_sync_gfile_boundary_aliases(gNew))


# Replace a gfile limiter/vessel point list from a single OGR polygon.
def update_gfile_vessel(g, vessel_file):
    polygons = read_ogr(vessel_file)
    if not polygons:
        raise ValueError(f'No OGR polygons found in {vessel_file}')
    if len(polygons) != 1:
        raise ValueError('gfile limiter data must be one OGR polygon')

    poly = close_ogr_polygon(polygons[0], block_id=1, verbose=False)
    lim = np.vstack((np.asarray(poly['r'], dtype=float), np.asarray(poly['z'], dtype=float)))

    gNew = copy.deepcopy(g)
    gNew['lim'] = lim
    gNew['limitr'] = int(lim.shape[1])
    return postprocess_gfile(_sync_gfile_boundary_aliases(gNew))


# Read a gfile, apply requested updates, and write the updated gfile.
def gfile_update(
    gfile_name,
    output_file,
    equ=None,
    rzpsi=None,
    vessel=None,
    rzpsi_psi_units='wb',
    gfile_psi_units='wb-per-rad',
):
    if equ is not None and rzpsi is not None:
        raise ValueError('Use only one of equ or rzpsi')
    if equ is None and rzpsi is None and vessel is None:
        raise ValueError('Nothing to update; provide equ, rzpsi, and/or vessel')

    print(f'Reading {gfile_name}')
    g = readg_g3d(gfile_name)

    if equ is not None:
        print(f'Updating rectangular grid from EQU file: {equ}')
        g = update_gfile_from_equ(g, equ, gfile_psi_units=gfile_psi_units)
    if rzpsi is not None:
        print(f'Updating rectangular grid from rzpsi.dat file: {rzpsi}')
        g = update_gfile_from_rzpsi(
            g,
            rzpsi,
            rzpsi_psi_units=rzpsi_psi_units,
            gfile_psi_units=gfile_psi_units,
        )
    if vessel is not None:
        print(f'Updating limiter from OGR file: {vessel}')
        g = update_gfile_vessel(g, vessel)

    print(f'Writing {output_file}')
    write_gfile(g, output_file)
    return output_file


# Command-line entry point for gfile_update.
def gfile_update_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Update selected fields in an EFIT gfile/geqdsk.'
    )
    parser.add_argument('gfile', help='Input EFIT gfile/geqdsk path')
    parser.add_argument('-o', '--output', required=True, help='Output gfile path')
    grid_group = parser.add_mutually_exclusive_group()
    grid_group.add_argument('--equ', help='Replace the rectangular flux grid from an EQU file')
    grid_group.add_argument('--rzpsi', help='Replace the rectangular flux grid from rzpsi.dat')
    parser.add_argument('--vessel', help='Replace limiter points from one OGR polygon')
    parser.add_argument(
        '--rzpsi-psi-units',
        choices=GFILE_PSI_UNITS,
        default='wb',
        help="Units of psi in --rzpsi input (default: wb)",
    )
    parser.add_argument(
        '--gfile-psi-units',
        choices=GFILE_PSI_UNITS,
        default='wb-per-rad',
        help="Units to store in the output gfile psirz field (default: wb-per-rad)",
    )
    args = parser.parse_args(argv)
    if args.equ is None and args.rzpsi is None and args.vessel is None:
        parser.error('provide at least one of --equ, --rzpsi, or --vessel')

    gfile_update(
        args.gfile,
        args.output,
        equ=args.equ,
        rzpsi=args.rzpsi,
        vessel=args.vessel,
        rzpsi_psi_units=args.rzpsi_psi_units,
        gfile_psi_units=args.gfile_psi_units,
    )
    return 0


# Mirror an in-memory gfile vertically about a specified Z plane.
def vertical_mirror_gfile(g, symmetry_point_z=0.0, reverse_curves=True):
    z0 = float(symmetry_point_z)
    gNew = copy.deepcopy(g)
    gNew['zmid'] = 2.0*z0 - float(g['zmid'])
    gNew['zmaxis'] = 2.0*z0 - float(g['zmaxis'])
    gNew['psirz'] = np.asarray(g['psirz'])[:, ::-1].copy()

    for field in ['bdry', 'lim']:
        values = np.asarray(gNew.get(field, []), dtype=float)
        if values.size == 0:
            continue
        values = values.copy()
        values[1, :] = 2.0*z0 - values[1, :]
        if reverse_curves:
            values = values[:, ::-1]
        gNew[field] = values

    return postprocess_gfile(_sync_gfile_boundary_aliases(gNew))


# Read a gfile, mirror it vertically, and write the mirrored gfile.
def gfile_vertical_mirror(
    gfile_name,
    output_file,
    symmetry_point_z=0.0,
    reverse_curves=True,
):
    print(f'Reading {gfile_name}')
    g = readg_g3d(gfile_name)
    gNew = vertical_mirror_gfile(
        g,
        symmetry_point_z=symmetry_point_z,
        reverse_curves=reverse_curves,
    )
    print(f'Writing {output_file}')
    write_gfile(gNew, output_file)
    return output_file


# Command-line entry point for gfile_vertical_mirror.
def gfile_vertical_mirror_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Mirror an EFIT gfile/geqdsk vertically about a Z location.'
    )
    parser.add_argument('gfile', help='Input EFIT gfile/geqdsk path')
    parser.add_argument('-o', '--output', required=True, help='Output gfile path')
    parser.add_argument(
        '--symmetry-point-z',
        type=float,
        default=0.0,
        help='Z coordinate of the mirror plane in meters (default: 0.0)',
    )
    parser.add_argument(
        '--keep-curve-order',
        action='store_true',
        help='Do not reverse boundary/limiter point order after reflection',
    )
    args = parser.parse_args(argv)
    gfile_vertical_mirror(
        args.gfile,
        args.output,
        symmetry_point_z=args.symmetry_point_z,
        reverse_curves=not args.keep_curve_order,
    )
    return 0


# Interpolate psirz onto a supplied Z grid, preserving the R grid.
def _interp_psirz_on_z(g, z_values):
    z_values = np.asarray(z_values, dtype=float)
    psirz = np.empty((int(g['mw']), z_values.size))
    for i in range(int(g['mw'])):
        psirz[i, :] = np.interp(z_values, g['Z'], g['psirz'][i, :])
    return psirz


# Remove adjacent duplicate points from a curve.
def _dedupe_curve_points(points, tol=1.0e-12):
    if points.size == 0:
        return points
    keep = [0]
    for i in range(1, points.shape[0]):
        if np.linalg.norm(points[i, :] - points[keep[-1], :]) > tol:
            keep.append(i)
    return points[keep, :]


# Return the forward closed-curve path between two point indices.
def _path_between_indices(points, i0, i1):
    if i0 <= i1:
        return points[i0:i1 + 1, :]
    return np.vstack((points[i0:, :], points[:i1 + 1, :]))


# Build a symmetric closed curve by keeping one side and mirroring it.
def _symmetrize_closed_curve_from_side(r, z, keep_side, symmetry_point_z, tol=1.0e-10):
    points = np.column_stack((np.asarray(r, dtype=float), np.asarray(z, dtype=float)))
    if points.shape[0] < 4:
        return points[:, 0], points[:, 1]
    if np.linalg.norm(points[0, :] - points[-1, :]) <= tol:
        points = points[:-1, :]

    z0 = float(symmetry_point_z)
    augmented = []
    npts = points.shape[0]
    for i in range(npts):
        p0 = points[i, :]
        p1 = points[(i + 1) % npts, :]
        augmented.append(p0)
        zlo = min(p0[1], p1[1])
        zhi = max(p0[1], p1[1])
        if zlo < z0 < zhi:
            frac = (z0 - p0[1])/(p1[1] - p0[1])
            augmented.append(p0 + frac*(p1 - p0))

    augmented = _dedupe_curve_points(np.asarray(augmented), tol=tol)
    crossing = np.where(np.abs(augmented[:, 1] - z0) <= tol)[0]
    if crossing.size < 2:
        return points[:, 0], points[:, 1]

    want_upper = keep_side == 'upper'
    best = None
    for i, i0 in enumerate(crossing):
        i1 = crossing[(i + 1) % crossing.size]
        path = _path_between_indices(augmented, int(i0), int(i1))
        if path.shape[0] < 2:
            continue
        interior = path[1:-1, 1] if path.shape[0] > 2 else path[:, 1]
        score = float(np.mean(interior - z0)) if interior.size else 0.0
        if (want_upper and score >= -tol) or ((not want_upper) and score <= tol):
            length = float(np.sum(np.linalg.norm(np.diff(path, axis=0), axis=1)))
            if best is None or length > best[0]:
                best = (length, path)

    if best is None:
        return points[:, 0], points[:, 1]

    kept = best[1]
    mirrored = kept[-2:0:-1, :].copy()
    mirrored[:, 1] = 2.0*z0 - mirrored[:, 1]
    combined = np.vstack((kept, mirrored, kept[0:1, :]))
    return combined[:, 0], combined[:, 1]


# Symmetrize an in-memory gfile by retaining the upper or lower side.
def symmetrize_gfile_from_side(
    g,
    keep_side='upper',
    symmetry_point_z=0.0,
    symmetrize_boundary=True,
    symmetrize_limiter=False,
):
    keep_side = keep_side.lower()
    if keep_side not in ('upper', 'lower'):
        raise ValueError("keep_side must be 'upper' or 'lower'")

    z0 = float(symmetry_point_z)
    z_old = np.asarray(g['Z'], dtype=float)
    half_span = min(float(z_old[-1] - z0), float(z0 - z_old[0]))
    if half_span <= 0.0:
        raise ValueError('symmetry point must lie inside the gfile Z grid')

    gNew = copy.deepcopy(g)
    z_new = np.linspace(z0 - half_span, z0 + half_span, int(g['mh']))
    if keep_side == 'upper':
        source_z = np.where(z_new >= z0, z_new, 2.0*z0 - z_new)
    else:
        source_z = np.where(z_new <= z0, z_new, 2.0*z0 - z_new)

    gNew['zdim'] = float(2.0*half_span)
    gNew['zmid'] = z0
    gNew['zmaxis'] = z0
    gNew['psirz'] = _interp_psirz_on_z(g, source_z)

    if symmetrize_boundary and np.asarray(gNew.get('bdry', [])).size:
        r, z = _symmetrize_closed_curve_from_side(
            gNew['bdry'][0, :],
            gNew['bdry'][1, :],
            keep_side,
            z0,
        )
        gNew['bdry'] = np.vstack((r, z))
        gNew['nbdry'] = int(gNew['bdry'].shape[1])

    if symmetrize_limiter and np.asarray(gNew.get('lim', [])).size:
        r, z = _symmetrize_closed_curve_from_side(
            gNew['lim'][0, :],
            gNew['lim'][1, :],
            keep_side,
            z0,
        )
        gNew['lim'] = np.vstack((r, z))
        gNew['limitr'] = int(gNew['lim'].shape[1])

    return postprocess_gfile(_sync_gfile_boundary_aliases(gNew))


# Read a gfile, symmetrize it from one side, and write the result.
def gfile_symmetrize(
    gfile_name,
    output_file,
    keep_side='upper',
    symmetry_point_z=0.0,
    symmetrize_boundary=True,
    symmetrize_limiter=False,
):
    print(f'Reading {gfile_name}')
    g = readg_g3d(gfile_name)
    gNew = symmetrize_gfile_from_side(
        g,
        keep_side=keep_side,
        symmetry_point_z=symmetry_point_z,
        symmetrize_boundary=symmetrize_boundary,
        symmetrize_limiter=symmetrize_limiter,
    )
    print(f'Writing {output_file}')
    write_gfile(gNew, output_file)
    return output_file


# Command-line entry point for gfile_symmetrize.
def gfile_symmetrize_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Create a vertically symmetric EFIT gfile/geqdsk from one side.'
    )
    parser.add_argument('gfile', help='Input EFIT gfile/geqdsk path')
    parser.add_argument('-o', '--output', required=True, help='Output gfile path')
    parser.add_argument(
        '--keep-side',
        choices=('upper', 'lower'),
        required=True,
        help='Side of the equilibrium to retain and mirror',
    )
    parser.add_argument(
        '--symmetry-point-z',
        type=float,
        default=0.0,
        help='Z coordinate of the symmetry plane in meters (default: 0.0)',
    )
    parser.add_argument(
        '--keep-boundary-as-is',
        action='store_true',
        help='Do not symmetrize the plasma boundary point list',
    )
    parser.add_argument(
        '--symmetrize-vessel',
        action='store_true',
        help='Also symmetrize the gfile limiter/vessel point list',
    )
    args = parser.parse_args(argv)
    gfile_symmetrize(
        args.gfile,
        args.output,
        keep_side=args.keep_side,
        symmetry_point_z=args.symmetry_point_z,
        symmetrize_boundary=not args.keep_boundary_as_is,
        symmetrize_limiter=args.symmetrize_vessel,
    )
    return 0


# Draw one gfile panel with flux contours, limiter, boundary, and axis.
def _plot_gfile_panel(ax, g, title, levels=48):
    r = np.asarray(g['R'])
    z = np.asarray(g['Z'])
    rr, zz = np.meshgrid(r, z, indexing='ij')
    psi = np.asarray(g['psirz'])
    pmin = float(np.nanmin(psi))
    pmax = float(np.nanmax(psi))
    if np.isfinite(pmin) and np.isfinite(pmax) and pmin < pmax:
        ax.contour(rr, zz, psi, levels=np.linspace(pmin, pmax, levels), colors='#667085', linewidths=0.35)

    if np.asarray(g.get('lim', [])).size:
        ax.plot(g['lim'][0, :], g['lim'][1, :], color='#111827', linewidth=1.2, label='lim')
    if np.asarray(g.get('bdry', [])).size:
        ax.plot(g['bdry'][0, :], g['bdry'][1, :], color='#2563eb', linewidth=1.2, label='bdry')
    ax.plot(float(g['rmaxis']), float(g['zmaxis']), marker='x', color='#dc2626', markersize=6, label='axis')
    ax.set_title(title)
    ax.set_xlabel('R [m]')
    ax.set_ylabel('Z [m]')
    ax.set_aspect('equal', adjustable='box')
    ax.grid(True, linewidth=0.35, alpha=0.5)


# Plot a side-by-side comparison of an input and transformed gfile.
def plot_gfile_comparison(input_gfile, output_gfile, output_plot, title=None, levels=48, show=False):
    import matplotlib.pyplot as plt

    g0 = readg_g3d(input_gfile)
    g1 = readg_g3d(output_gfile)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), constrained_layout=True)
    _plot_gfile_panel(axes[0], g0, Path(input_gfile).name, levels=levels)
    _plot_gfile_panel(axes[1], g1, Path(output_gfile).name, levels=levels)
    if title:
        fig.suptitle(title)
    handles, labels = axes[1].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc='lower center', ncol=len(handles))
    fig.savefig(output_plot, dpi=220)
    print(f'Wrote {output_plot}')
    if show:
        plt.show()
    else:
        plt.close(fig)
    return output_plot


# Generate transform output files and PNGs for visual inspection.
def plot_gfile_transform_tests(
    gfile_name,
    output_dir='gfile_transform_tests',
    equ=None,
    rzpsi=None,
    vessel=None,
    keep_side='both',
    symmetry_point_z=0.0,
    symmetrize_vessel=False,
    rzpsi_psi_units='wb',
    gfile_psi_units='wb-per-rad',
    levels=48,
    show=False,
):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    gfile_path = Path(gfile_name)
    outputs = []

    mirror_file = output_dir / f'{gfile_path.name}.vertical_mirror'
    mirror_plot = output_dir / 'vertical_mirror.png'
    gfile_vertical_mirror(gfile_name, mirror_file, symmetry_point_z=symmetry_point_z)
    plot_gfile_comparison(gfile_name, mirror_file, mirror_plot, title='vertical mirror', levels=levels, show=show)
    outputs.append(mirror_plot)

    sides = ('upper', 'lower') if keep_side == 'both' else (keep_side,)
    for side in sides:
        suffix = f'symmetrize_{side}_vessel' if symmetrize_vessel else f'symmetrize_{side}'
        sym_file = output_dir / f'{gfile_path.name}.{suffix}'
        sym_plot = output_dir / f'{suffix}.png'
        gfile_symmetrize(
            gfile_name,
            sym_file,
            keep_side=side,
            symmetry_point_z=symmetry_point_z,
            symmetrize_limiter=symmetrize_vessel,
        )
        title = f'symmetrize {side}'
        if symmetrize_vessel:
            title += ' with vessel'
        plot_gfile_comparison(gfile_name, sym_file, sym_plot, title=title, levels=levels, show=show)
        outputs.append(sym_plot)

    if equ is not None or rzpsi is not None or vessel is not None:
        update_file = output_dir / f'{gfile_path.name}.update'
        update_plot = output_dir / 'update.png'
        gfile_update(
            gfile_name,
            update_file,
            equ=equ,
            rzpsi=rzpsi,
            vessel=vessel,
            rzpsi_psi_units=rzpsi_psi_units,
            gfile_psi_units=gfile_psi_units,
        )
        plot_gfile_comparison(gfile_name, update_file, update_plot, title='gfile update', levels=levels, show=show)
        outputs.append(update_plot)

    return outputs


# Command-line entry point for plot_gfile_transform_tests.
def plot_gfile_transform_tests_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Generate gfile transform outputs and before/after plots for visual inspection.'
    )
    parser.add_argument('gfile', help='Input EFIT gfile/geqdsk path')
    parser.add_argument(
        '-o',
        '--output-dir',
        default='gfile_transform_tests',
        help='Directory for generated gfiles and PNGs (default: gfile_transform_tests)',
    )
    grid_group = parser.add_mutually_exclusive_group()
    grid_group.add_argument('--equ', help='Also test gfile_update using this EQU file')
    grid_group.add_argument('--rzpsi', help='Also test gfile_update using this rzpsi.dat file')
    parser.add_argument('--vessel', help='Also test gfile_update using this OGR vessel file')
    parser.add_argument(
        '--keep-side',
        choices=('upper', 'lower', 'both'),
        default='both',
        help='Symmetrize side(s) to test (default: both)',
    )
    parser.add_argument(
        '--symmetry-point-z',
        type=float,
        default=0.0,
        help='Z coordinate of the mirror/symmetry plane in meters (default: 0.0)',
    )
    parser.add_argument(
        '--symmetrize-vessel',
        action='store_true',
        help='Also symmetrize the gfile limiter/vessel in symmetrize plots',
    )
    parser.add_argument(
        '--rzpsi-psi-units',
        choices=GFILE_PSI_UNITS,
        default='wb',
        help="Units of psi in --rzpsi input (default: wb)",
    )
    parser.add_argument(
        '--gfile-psi-units',
        choices=GFILE_PSI_UNITS,
        default='wb-per-rad',
        help="Units to store in generated gfiles (default: wb-per-rad)",
    )
    parser.add_argument('--levels', type=int, default=48, help='Number of contour levels')
    parser.add_argument('--show', action='store_true', help='Show plots interactively')
    args = parser.parse_args(argv)

    plot_gfile_transform_tests(
        args.gfile,
        output_dir=args.output_dir,
        equ=args.equ,
        rzpsi=args.rzpsi,
        vessel=args.vessel,
        keep_side=args.keep_side,
        symmetry_point_z=args.symmetry_point_z,
        symmetrize_vessel=args.symmetrize_vessel,
        rzpsi_psi_units=args.rzpsi_psi_units,
        gfile_psi_units=args.gfile_psi_units,
        levels=args.levels,
        show=args.show,
    )
    return 0


# Plot OGR polygons, optionally with psi/topology overlays.
def plot_ogr_files(
    filenames,
    label_elements=False,
    output='ogr_plot.png',
    show=False,
    rzpsi=None,
    levels=96,
    mark_topology=None,
):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    if rzpsi is not None:
        from solps_routines.plotting.rzpsi_cases import (
            local_levels,
            plot_rzpsi_box,
            plot_rzpsi_contours,
            read_rzpsi,
        )

        rzpsi_data = read_rzpsi(Path(rzpsi))
        plot_rzpsi_contours(ax, rzpsi_data, local_levels(rzpsi_data, levels))
        plot_rzpsi_box(ax, rzpsi_data)

    if mark_topology is not None:
        from solps_routines.plotting.rzpsi_cases import plot_gfile_topology

        plot_gfile_topology(ax, Path(mark_topology))

    for filename in filenames:
        polygons = close_ogr_polygons(order_ogr_polygons(read_ogr(filename)), verbose=True)
        total_elements = 0
        print(f'{filename}:')
        for block_id, poly in enumerate(polygons, start=1):
            n_points = np.asarray(poly['r']).size
            n_elements = max(n_points - 1, 0)
            total_elements += n_elements
            print(f'  block {block_id}: points={n_points}, elements={n_elements}')
        print(f'  total elements={total_elements}')
        _plot_ogr_polygons(ax, polygons, filename=filename, label_elements=label_elements)

    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('R (m)')
    ax.set_ylabel('Z (m)')
    ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5))
    ax.grid(True)
    fig.tight_layout()
    fig.savefig(output, dpi=260)
    print(f'Wrote {output}')
    if show:
        plt.show()
    else:
        plt.close(fig)


# Command-line entry point for plot_ogr.
def plot_ogr_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Plot one or more two-column OGR coordinate files.'
    )
    parser.add_argument('files', nargs='+', help='Input OGR coordinate files')
    parser.add_argument(
        '--label-elements',
        action='store_true',
        help='Label adjacent OGR elements as block.element',
    )
    parser.add_argument(
        '--output',
        default='ogr_plot.png',
        help='Output PNG/PDF path (default: ogr_plot.png)',
    )
    parser.add_argument(
        '--rzpsi',
        type=Path,
        help='Overlay psi contours from rzpsi.dat',
    )
    parser.add_argument(
        '--levels',
        type=int,
        default=96,
        help='Number of psi contour levels when --rzpsi is used',
    )
    parser.add_argument(
        '--mark-topology',
        nargs='?',
        const=Path('gfile'),
        type=Path,
        help='Mark separatrix and X-points from an EFIT gfile (default: ./gfile)',
    )
    parser.add_argument('--show', action='store_true', help='Show the plot interactively')

    args = parser.parse_args(argv)
    if args.mark_topology is not None and not args.mark_topology.is_file():
        parser.error(f'Missing topology gfile: {args.mark_topology.resolve()}')

    plot_ogr_files(
        args.files,
        label_elements=args.label_elements,
        output=args.output,
        show=args.show,
        rzpsi=args.rzpsi,
        levels=args.levels,
        mark_topology=args.mark_topology,
    )
    return 0


# Read one or more OGR polygons, converting file mm to internal m.
def read_ogr(filename):
    polygons = []
    coords = []

    # Store the current coordinate block as one polygon.
    def flush_coords():
        if coords:
            arr = np.asarray(coords, dtype=float)*0.001
            polygons.append({'r': arr[:, 0], 'z': arr[:, 1]})
            coords.clear()

    with open(filename, 'r') as fid:
        for line in fid:
            if len(line.strip()) == 0:
                flush_coords()
                continue

            vals = line.split()
            if len(vals) < 2:
                raise ValueError(f'Invalid OGR coordinate line in {filename}: {line.rstrip()}')
            coords.append([float(vals[0]), float(vals[1])])

    flush_coords()
    return polygons


# Write OGR polygons, converting internal m to file mm.
def write_ogr(filename, polygons):
    with open(filename, 'w') as fid:
        for i, poly in enumerate(polygons):
            r = np.asarray(poly['r'])
            z = np.asarray(poly['z'])
            if r.shape != z.shape:
                raise ValueError('OGR r and z arrays must have matching shapes')

            for ri, zi in zip(r, z):
                fid.write(f'{ri*1000.0:12.4f} {zi*1000.0:12.4f}\n')

            if i < len(polygons) - 1:
                fid.write('\n')


# Calculate point-to-line-segment distances for one or more points.
def _point_line_distance(points, start, end):
    points = np.asarray(points)
    start = np.asarray(start)
    end = np.asarray(end)
    seg = end - start
    seg_len2 = np.dot(seg, seg)

    if seg_len2 == 0:
        return np.linalg.norm(points - start, axis=1)

    rel = points - start
    t = np.clip(rel @ seg / seg_len2, 0.0, 1.0)
    proj = start + t[:, None]*seg
    return np.linalg.norm(points - proj, axis=1)


# Return the Douglas-Peucker point mask for a polyline.
def _douglas_peucker_keep(points, tolerance):
    n = points.shape[0]
    keep = np.zeros(n, dtype=bool)
    keep[0] = True
    keep[-1] = True

    # Recursively mark points needed to satisfy the tolerance.
    def recurse(i0, i1):
        if i1 <= i0 + 1:
            return

        interior = points[i0 + 1:i1]
        dist = _point_line_distance(interior, points[i0], points[i1])
        imax = int(np.argmax(dist))
        dmax = dist[imax]

        if dmax > tolerance:
            ikeep = i0 + 1 + imax
            keep[ikeep] = True
            recurse(i0, ikeep)
            recurse(ikeep, i1)

    recurse(0, n - 1)
    return keep


# Test whether a polyline is closed within a distance tolerance.
def _is_closed_polyline(points, tolerance):
    if points.shape[0] < 3:
        return False
    return np.linalg.norm(points[0] - points[-1]) <= tolerance


# Simplify one OGR polygon with Douglas-Peucker reduction.
def simplify_ogr_polygon(poly, tolerance):
    r = np.asarray(poly['r'])
    z = np.asarray(poly['z'])
    points = np.column_stack((r, z))

    if points.shape[0] <= 2:
        return {'r': r.copy(), 'z': z.copy()}

    closed = _is_closed_polyline(points, tolerance=1e-12)
    work = points[:-1] if closed else points

    if work.shape[0] <= 2:
        simplified = work
    elif closed:
        i0 = int(np.argmin(work[:, 0]))
        rolled = np.roll(work, -i0, axis=0)
        rolled_closed = np.vstack((rolled, rolled[0]))
        keep = _douglas_peucker_keep(rolled_closed, tolerance)
        simplified = rolled_closed[keep]
    else:
        keep = _douglas_peucker_keep(work, tolerance)
        simplified = work[keep]

    return {'r': simplified[:, 0], 'z': simplified[:, 1]}


# Measure the maximum distance from original points to a reduced polyline.
def _max_distance_to_polyline(points, reduced_points):
    if points.shape[0] == 0:
        return 0.0
    if reduced_points.shape[0] == 1:
        return float(np.max(np.linalg.norm(points - reduced_points[0], axis=1)))

    best = np.full(points.shape[0], np.inf)
    for i in range(reduced_points.shape[0] - 1):
        dist = _point_line_distance(points, reduced_points[i], reduced_points[i + 1])
        best = np.minimum(best, dist)
    return float(np.max(best))


# Simplify all polygons in an OGR file and write the reduced file.
def simplify_ogr_file(input_file, output_file, tolerance):
    if tolerance < 0:
        raise ValueError('tolerance must be non-negative')

    print(f'Reading {input_file}')
    polygons = close_ogr_polygons(order_ogr_polygons(read_ogr(input_file)), verbose=True)
    if not polygons:
        raise ValueError(f'No OGR polygons found in {input_file}')

    reduced = []
    total_in = 0
    total_out = 0
    max_error = 0.0

    for i, poly in enumerate(polygons, start=1):
        points = np.column_stack((poly['r'], poly['z']))
        new_poly = simplify_ogr_polygon(poly, tolerance)
        new_points = np.column_stack((new_poly['r'], new_poly['z']))
        err = _max_distance_to_polyline(points, new_points)

        total_in += points.shape[0]
        total_out += new_points.shape[0]
        max_error = max(max_error, err)
        reduced.append(close_ogr_polygon(new_poly, block_id=i, verbose=True))

        print(
            f'  block {i}: points {points.shape[0]} -> {new_points.shape[0]}, '
            f'max_error={err:.6e} m'
        )

    print(f'Total points: {total_in} -> {total_out}')
    print(f'Max error: {max_error:.6e} m')
    print(f'Writing {output_file}')
    write_ogr(output_file, reduced)
    return output_file


# Command-line entry point for simplify_ogr_file.
def simplify_ogr_file_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Simplify/reduce OGR polylines using a distance tolerance.'
    )
    parser.add_argument('input_ogr', help='Input OGR coordinate file')
    parser.add_argument('output_ogr', help='Output simplified OGR coordinate file')
    parser.add_argument(
        'tolerance',
        type=float,
        help='Maximum allowed point-to-simplified-polyline distance in meters',
    )

    args = parser.parse_args(argv)
    simplify_ogr_file(args.input_ogr, args.output_ogr, args.tolerance)
    return 0


# Round a point into a hashable graph key.
def _point_key(point, ndigits=12):
    return tuple(np.round(point, ndigits))


# Order unordered OGR edges into connected polyline blocks.
def _order_edges(points, edges):
    key_to_point = {}
    adjacency = {}
    edge_keys = []

    for edge_id, (i0, i1) in enumerate(edges):
        k0 = _point_key(points[i0])
        k1 = _point_key(points[i1])
        key_to_point.setdefault(k0, points[i0])
        key_to_point.setdefault(k1, points[i1])
        edge_keys.append((k0, k1))
        adjacency.setdefault(k0, []).append((k1, edge_id))
        adjacency.setdefault(k1, []).append((k0, edge_id))

    unused = set(range(len(edges)))
    ordered_blocks = []

    while unused:
        endpoints = [
            key for key, nbrs in adjacency.items()
            if len([edge_id for _, edge_id in nbrs if edge_id in unused]) == 1
        ]
        if endpoints:
            start = sorted(endpoints)[0]
        else:
            candidate_edges = [edge_keys[i] for i in unused]
            start = sorted([key for edge in candidate_edges for key in edge])[0]

        chain = [start]
        current = start
        previous = None

        while True:
            choices = [
                (nbr, edge_id) for nbr, edge_id in adjacency[current]
                if edge_id in unused and nbr != previous
            ]
            if not choices:
                choices = [
                    (nbr, edge_id) for nbr, edge_id in adjacency[current]
                    if edge_id in unused
                ]
            if not choices:
                break

            nbr, edge_id = choices[0]
            unused.remove(edge_id)
            chain.append(nbr)
            previous, current = current, nbr

        arr = np.asarray([key_to_point[key] for key in chain])
        ordered_blocks.append({'r': arr[:, 0], 'z': arr[:, 1]})

    return ordered_blocks


# Infer edge pairs from one raw OGR block.
def _edges_from_ogr_block(points):
    if points.shape[0] < 2:
        return []

    adjacent_edges = [(i, i + 1) for i in range(points.shape[0] - 1)]
    if points.shape[0] % 2 == 0:
        pair_edges = [(i, i + 1) for i in range(0, points.shape[0], 2)]
        pair_components, pair_max_degree = _edge_graph_stats(points, pair_edges)
        adjacent_components, adjacent_max_degree = _edge_graph_stats(points, adjacent_edges)

        if (
            pair_components < adjacent_components
            or (pair_components == adjacent_components and pair_max_degree < adjacent_max_degree)
        ):
            return pair_edges

    return adjacent_edges


# Count graph components and maximum node degree for candidate edges.
def _edge_graph_stats(points, edges):
    adjacency = {}
    for i0, i1 in edges:
        k0 = _point_key(points[i0])
        k1 = _point_key(points[i1])
        adjacency.setdefault(k0, set()).add(k1)
        adjacency.setdefault(k1, set()).add(k0)

    unseen = set(adjacency)
    components = 0
    while unseen:
        components += 1
        stack = [unseen.pop()]
        while stack:
            key = stack.pop()
            for nbr in adjacency[key]:
                if nbr in unseen:
                    unseen.remove(nbr)
                    stack.append(nbr)

    max_degree = max((len(nbrs) for nbrs in adjacency.values()), default=0)
    return components, max_degree


# Order polygons in an OGR file and write the result.
def order_ogr_file(input_file, output_file):
    print(f'Reading {input_file}')
    polygons = read_ogr(input_file)
    if not polygons:
        raise ValueError(f'No OGR polygons found in {input_file}')

    ordered = close_ogr_polygons(order_ogr_polygons(polygons, verbose=True), verbose=True)
    print(f'Writing {output_file}')
    write_ogr(output_file, ordered)
    return output_file


# Order a list of OGR polygons into connected blocks.
def order_ogr_polygons(polygons, verbose=False):
    ordered = []
    for i, poly in enumerate(polygons, start=1):
        points = np.column_stack((poly['r'], poly['z']))
        edges = _edges_from_ogr_block(points)
        if not edges:
            ordered.append({'r': points[:, 0], 'z': points[:, 1]})
            if verbose:
                print(f'  block {i}: points={points.shape[0]}, no edges')
            continue

        new_blocks = _order_edges(points, edges)
        ordered.extend(new_blocks)
        if verbose:
            counts = ', '.join(str(block['r'].size) for block in new_blocks)
            print(
                f'  block {i}: points={points.shape[0]}, edges={len(edges)}, '
                f'ordered_blocks={len(new_blocks)} ({counts} points)'
            )

    return ordered


# Test whether separate R,Z arrays represent a closed curve.
def _points_are_closed(r, z, tolerance=1e-12):
    if r.size < 2:
        return False
    return np.hypot(r[0] - r[-1], z[0] - z[-1]) <= tolerance


# Append the first point to an OGR polygon if it is not already closed.
def close_ogr_polygon(poly, block_id=None, verbose=False, tolerance=1e-12):
    r = np.asarray(poly['r'])
    z = np.asarray(poly['z'])
    if r.size == 0:
        return {'r': r.copy(), 'z': z.copy()}

    if _points_are_closed(r, z, tolerance=tolerance):
        return {'r': r.copy(), 'z': z.copy()}

    if verbose:
        if block_id is None:
            print('Adding element to close polygon')
        else:
            print(f'Adding element to close polygon for block {block_id}')

    return {
        'r': np.concatenate((r, r[:1])),
        'z': np.concatenate((z, z[:1])),
    }


# Close every polygon in a list of OGR polygons.
def close_ogr_polygons(polygons, verbose=False, tolerance=1e-12):
    return [
        close_ogr_polygon(poly, block_id=i, verbose=verbose, tolerance=tolerance)
        for i, poly in enumerate(polygons, start=1)
    ]


# Command-line entry point for order_ogr_file.
def order_ogr_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Order OGR points so each block follows connected polygon/polyline geometry.'
    )
    parser.add_argument('input_ogr', help='Input OGR coordinate file')
    parser.add_argument('output_ogr', help='Output ordered OGR coordinate file')

    args = parser.parse_args(argv)
    order_ogr_file(args.input_ogr, args.output_ogr)
    return 0


# Parse an OGR element label of the form N or block.N.
def _parse_ogr_element_label(label):
    parts = str(label).split('.')
    if len(parts) == 1:
        return 1, int(parts[0])
    if len(parts) == 2:
        return int(parts[0]), int(parts[1])
    raise ValueError('Element label must be N or block.N')


# Split one OGR element into equal-length sub-elements.
def refine_ogr_element(input_file, output_file, element_label, nsections=2):
    if nsections < 2:
        raise ValueError('nsections must be at least 2')

    block_id, element_id = _parse_ogr_element_label(element_label)
    print(f'Reading {input_file}')
    polygons = close_ogr_polygons(order_ogr_polygons(read_ogr(input_file)), verbose=True)

    if block_id < 1 or block_id > len(polygons):
        raise ValueError(f'Block {block_id} not found in {input_file}')

    poly = polygons[block_id - 1]
    r = np.asarray(poly['r'])
    z = np.asarray(poly['z'])
    n_elements = r.size - 1

    if element_id < 1 or element_id > n_elements:
        raise ValueError(
            f'Element {block_id}.{element_id} not found; block has {n_elements} elements'
        )

    i0 = element_id - 1
    p0 = np.array([r[i0], z[i0]])
    p1 = np.array([r[i0 + 1], z[i0 + 1]])
    t = np.linspace(0.0, 1.0, nsections + 1)
    new_points = p0[None, :] + t[:, None]*(p1 - p0)
    inserted = new_points[1:-1]

    new_r = np.concatenate((r[:i0 + 1], inserted[:, 0], r[i0 + 1:]))
    new_z = np.concatenate((z[:i0 + 1], inserted[:, 1], z[i0 + 1:]))
    polygons[block_id - 1] = {'r': new_r, 'z': new_z}
    polygons = close_ogr_polygons(order_ogr_polygons(polygons), verbose=True)

    print(
        f'Refined element {block_id}.{element_id}: '
        f'1 section -> {nsections} sections'
    )
    print(f'Block {block_id}: points {r.size} -> {new_r.size}')
    print(f'Writing {output_file}')
    write_ogr(output_file, polygons)
    return output_file


# Command-line entry point for refine_ogr_element.
def refine_ogr_elements_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Split one labeled OGR element into multiple equal sections.'
    )
    parser.add_argument('input_ogr', help='Input OGR coordinate file')
    parser.add_argument('output_ogr', help='Output refined OGR coordinate file')
    parser.add_argument('element', help='Element label, either N or block.N')
    parser.add_argument(
        'nsections',
        nargs='?',
        type=int,
        default=2,
        help='Number of sections to split the element into (default: 2)',
    )

    args = parser.parse_args(argv)
    try:
        _parse_ogr_element_label(Path(args.output_ogr).name)
    except ValueError:
        pass
    else:
        parser.error(
            f"output filename {args.output_ogr!r} looks like an element label; "
            "did you omit the output filename?"
        )

    refine_ogr_element(args.input_ogr, args.output_ogr, args.element, args.nsections)
    return 0


# Return a normal offset for placing a segment label.
def _segment_label_offset(r0, z0, r1, z1, distance):
    dr = r1 - r0
    dz = z1 - z0
    length = np.hypot(dr, dz)
    if length == 0.0:
        return 0.0, distance
    return -distance*dz/length, distance*dr/length


# Label OGR segment and point indices on a plot axis.
def _plot_ogr_labels(ax, r, z, block_id, label_segments=True, label_points=False):
    if label_points:
        for i, (ri, zi) in enumerate(zip(r, z), start=1):
            ax.text(ri, zi, f'{block_id}.p{i}', fontsize=7, ha='center', va='center')

    if label_segments:
        for i in range(len(r) - 1):
            rm = 0.5*(r[i] + r[i + 1])
            zm = 0.5*(z[i] + z[i + 1])
            offset = _segment_label_offset(r[i], z[i], r[i + 1], z[i + 1], 5.0)
            ax.annotate(
                f'{block_id}.{i + 1}',
                (rm, zm),
                xytext=offset,
                textcoords='offset points',
                fontsize=8,
                ha='center',
                va='center',
            )


# Plot one or more OGR polygons on an existing axis.
def _plot_ogr_polygons(
    ax,
    polygons,
    filename=None,
    label_elements=False,
    label_points=False,
    color=None,
):
    for block_id, poly in enumerate(polygons, start=1):
        r = poly['r']
        z = poly['z']
        if filename is None:
            label = f'block {block_id}'
        else:
            label = filename if len(polygons) == 1 else f'{filename}:{block_id}'

        ax.plot(r, z, '-o', label=label, color=color)
        if label_elements or label_points:
            _plot_ogr_labels(
                ax,
                r,
                z,
                block_id,
                label_segments=label_elements,
                label_points=label_points,
            )


# Plot structure.dat polylines and optional structure/element labels.
def _plot_structures(ax, structures, label_elements=True, label_structures=True):
    nonempty = [points for points in structures if points.shape[0] > 0]
    if nonempty:
        all_points = np.vstack(nonempty)
        plot_center = 0.5*(np.min(all_points, axis=0) + np.max(all_points, axis=0))
    else:
        plot_center = np.zeros(2)

    for structure_id, points in enumerate(structures, start=1):
        r = points[:, 0]
        z = points[:, 1]
        line, = ax.plot(r, z, '-o', label=f'structure {structure_id}')

        if label_structures and points.shape[0] > 1:
            segment_lengths = np.hypot(np.diff(r), np.diff(z))
            ilongest = int(np.argmax(segment_lengths))
            rm = 0.5*(r[ilongest] + r[ilongest + 1])
            zm = 0.5*(z[ilongest] + z[ilongest + 1])
            dr = r[ilongest + 1] - r[ilongest]
            dz = z[ilongest + 1] - z[ilongest]
            normal_toward_center = (
                -dz*(plot_center[0] - rm) + dr*(plot_center[1] - zm)
            )
            label_distance = 20.0 if normal_toward_center >= 0.0 else -12.0
            offset = _segment_label_offset(
                r[ilongest],
                z[ilongest],
                r[ilongest + 1],
                z[ilongest + 1],
                label_distance,
            )
            ax.annotate(
                f'S{structure_id}',
                (rm, zm),
                xytext=offset,
                textcoords='offset points',
                color=line.get_color(),
                fontsize=10,
                fontweight='bold',
                ha='center',
                va='center',
            )

        if not label_elements:
            continue

        for i in range(points.shape[0] - 1):
            rm = 0.5*(r[i] + r[i + 1])
            zm = 0.5*(z[i] + z[i + 1])
            offset = _segment_label_offset(r[i], z[i], r[i + 1], z[i + 1], 5.0)
            ax.annotate(
                f'{structure_id}.{i + 1}',
                (rm, zm),
                xytext=offset,
                textcoords='offset points',
                color=line.get_color(),
                fontsize=8,
                ha='center',
                va='center',
            )


# Plot OGR element labels to help choose structure.dat groups.
def plot_ogr_for_structure_selection(
    ogr_file,
    output_png=None,
    show=True,
    label_segments=True,
    label_points=False,
):
    import matplotlib.pyplot as plt

    polygons = close_ogr_polygons(order_ogr_polygons(read_ogr(ogr_file)), verbose=True)
    if not polygons:
        raise ValueError(f'No OGR polygons found in {ogr_file}')

    print(f'Reading {ogr_file}')
    print(f'OGR blocks: {len(polygons)}')

    fig, ax = plt.subplots()
    for block_id, poly in enumerate(polygons, start=1):
        r = poly['r']
        z = poly['z']
        nseg = max(r.size - 1, 0)
        print(f'  block {block_id}: points={r.size}, adjacent_segments={nseg}')
    _plot_ogr_polygons(
        ax,
        polygons,
        label_elements=label_segments,
        label_points=label_points,
    )

    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('R (m)')
    ax.set_ylabel('Z (m)')
    ax.set_title(ogr_file)
    ax.grid(True)
    ax.legend()

    if output_png:
        print(f'Writing {output_png}')
        fig.savefig(output_png, dpi=200, bbox_inches='tight')

    if show:
        plt.show()
    else:
        plt.close(fig)

    return polygons


# Plot the source OGR labels beside generated structure.dat groups.
def plot_ogr_structure_conversion(
    ogr_file,
    polygons,
    structures,
    output_png=None,
    show=False,
    label_segments=True,
    label_points=False,
):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharex=True, sharey=True)
    ax_ogr, ax_struct = axes

    _plot_ogr_polygons(
        ax_ogr,
        polygons,
        filename=ogr_file,
        label_elements=label_segments,
        label_points=label_points,
    )
    ax_ogr.set_title('OGR elements')

    _plot_structures(ax_struct, structures, label_elements=label_segments)
    ax_struct.set_title('structure.dat groups')

    for ax in axes:
        ax.set_aspect('equal', adjustable='box')
        ax.set_xlabel('R (m)')
        ax.set_ylabel('Z (m)')
        ax.grid(True)
        ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5))

    fig.tight_layout()

    if output_png:
        print(f'Writing {output_png}')
        fig.savefig(output_png, dpi=200, bbox_inches='tight')

    if show:
        plt.show()
    else:
        plt.close(fig)


# Command-line entry point for convert_ogr_to_structure_dat.
def convert_ogr_to_structure_dat_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Convert grouped OGR elements to a GOAT/SOLPS structure.dat file.'
    )
    parser.add_argument('ogr_file', help='Input OGR coordinate file')
    parser.add_argument('structure_dat', help='Output structure.dat file')
    parser.add_argument(
        'groups',
        nargs='*',
        help='Element groups, e.g. "72:74,1" "2:67" "68:71".',
    )
    parser.add_argument(
        '--group',
        action='append',
        help='Element group, e.g. "72:74,1" or "2:67". Repeat for each structure.',
    )
    parser.add_argument('--png', help='Save labeled plot to this PNG file')
    parser.add_argument('--show', action='store_true', help='Show the labeled plot window')
    parser.add_argument('--no-show', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument(
        '--label-points',
        action='store_true',
        help='Also label each point as block.pN',
    )
    parser.add_argument(
        '--no-label-segments',
        action='store_true',
        help='Do not label adjacent segments as block.N',
    )

    args = parser.parse_args(argv)
    group_texts = expand_ogr_group_arguments((args.group or []) + args.groups)
    if not group_texts:
        parser.error('at least one element group is required')

    groups = [parse_ogr_element_group(group) for group in group_texts]
    convert_ogr_to_structure_dat(
        args.ogr_file,
        args.structure_dat,
        groups,
        output_png=args.png,
        show=args.show and not args.no_show,
        label_segments=not args.no_label_segments,
        label_points=args.label_points,
    )
    return 0


# Command-line entry point for plot_structure_dat.
def plot_structure_dat_main(argv=None):
    parser = argparse.ArgumentParser(
        description='Plot a GOAT/SOLPS structure.dat file.'
    )
    parser.add_argument(
        'structure_dat',
        nargs='?',
        default='structure.dat',
        help='Input structure.dat file (default: structure.dat)',
    )
    parser.add_argument(
        '--ogr',
        help='Optional OGR file used to show original OGR element labels beside structure groups',
    )
    parser.add_argument(
        '--label-elements',
        action='store_true',
        help='Label original OGR elements; requires --ogr',
    )
    parser.add_argument('--output', default='structure_dat_plot.png', help='Output PNG/PDF path')
    parser.add_argument('--show', action='store_true', help='Show the plot interactively')

    args = parser.parse_args(argv)
    if args.label_elements and not args.ogr:
        parser.error('--label-elements requires --ogr so labels match original OGR indices')

    plot_structure_dat(
        args.structure_dat,
        ogr_file=args.ogr,
        output=args.output,
        show=args.show,
        label_elements=args.label_elements,
    )
    return 0


# Plot a structure.dat file, optionally against the source OGR geometry.
def plot_structure_dat(
    structure_dat,
    ogr_file=None,
    output='structure_dat_plot.png',
    show=False,
    label_elements=False,
):
    import matplotlib.pyplot as plt

    print(f'Reading {structure_dat}')
    structures = read_structure_dat(structure_dat)
    print(f'Structures: {len(structures)}')
    for i, points in enumerate(structures, start=1):
        print(f'  structure {i}: points={points.shape[0]}, elements={max(points.shape[0] - 1, 0)}')

    if ogr_file:
        polygons = close_ogr_polygons(order_ogr_polygons(read_ogr(ogr_file)), verbose=True)
        if not polygons:
            raise ValueError(f'No OGR polygons found in {ogr_file}')
        plot_ogr_structure_conversion(
            ogr_file,
            polygons,
            structures,
            output_png=output,
            show=show,
            label_segments=label_elements,
            label_points=False,
        )
        return output

    fig, ax = plt.subplots()
    _plot_structures(ax, structures, label_elements=False)
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('R (m)')
    ax.set_ylabel('Z (m)')
    ax.set_title(structure_dat)
    ax.grid(True)
    ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5))
    fig.tight_layout()

    if output:
        print(f'Writing {output}')
        fig.savefig(output, dpi=200, bbox_inches='tight')

    if show:
        plt.show()
    else:
        plt.close(fig)

    return output


# Expand command-line OGR group arguments, including bracketed lists.
def expand_ogr_group_arguments(texts):
    groups = []
    for text in texts:
        text = text.strip()
        if not text:
            continue

        if '[' not in text:
            groups.append(text)
            continue

        current = []
        depth = 0
        for char in text:
            if char == '[':
                if depth == 0:
                    current = []
                else:
                    current.append(char)
                depth += 1
            elif char == ']':
                depth -= 1
                if depth < 0:
                    raise ValueError(f'Unmatched "]" in group argument: {text}')
                if depth == 0:
                    groups.append(''.join(current).strip())
                else:
                    current.append(char)
            elif depth > 0:
                current.append(char)
            elif char in ', ':
                continue
            else:
                groups.append(text)
                break

        if depth != 0:
            raise ValueError(f'Unmatched "[" in group argument: {text}')

    return groups


# Parse one OGR element group specification into element indices.
def parse_ogr_element_group(text):
    text = text.strip()
    if text.startswith('[') and text.endswith(']'):
        text = text[1:-1]

    group = []
    for item in text.split(','):
        item = item.strip()
        if not item:
            continue

        if ':' in item:
            start_text, stop_text = item.split(':', 1)
            start = int(start_text)
            stop = int(stop_text)
            step = 1 if stop >= start else -1
            group.extend(range(start, stop + step, step))
        else:
            group.append(int(item))

    if not group:
        raise ValueError(f'Empty OGR element group: {text}')
    return group


# Convert selected OGR element groups to a GOAT/SOLPS structure.dat file.
def convert_ogr_to_structure_dat(
    ogr_file,
    structure_dat,
    groups,
    output_png=None,
    show=False,
    label_segments=True,
    label_points=False,
):
    polygons = close_ogr_polygons(order_ogr_polygons(read_ogr(ogr_file)), verbose=True)
    if len(polygons) != 1:
        raise ValueError('Element grouping currently expects exactly one ordered OGR block')

    poly = polygons[0]
    r = np.asarray(poly['r'])
    z = np.asarray(poly['z'])
    n_elements = r.size - 1

    print(f'Reading {ogr_file}')
    print(f'OGR blocks: {len(polygons)}')
    print(f'  block 1: points={r.size}, elements={n_elements}')

    structures = []
    element_counts = np.zeros(n_elements + 1, dtype=int)
    for i, group in enumerate(groups, start=1):
        for elem in group:
            if elem < 1 or elem > n_elements:
                raise ValueError(f'Element {elem} out of range 1:{n_elements}')
            element_counts[elem] += 1

        pts, nbreaks = points_from_element_group(r, z, group)
        structures.append(pts)
        print(
            f'  structure {i}: elements={format_ogr_element_group(group)}, '
            f'points={pts.shape[0]}'
        )
        if nbreaks:
            print(f'    warning: group contains {nbreaks} disconnected chain break(s)')

    repeated = [i for i in range(1, n_elements + 1) if element_counts[i] > 1]
    missing = [i for i in range(1, n_elements + 1) if element_counts[i] == 0]
    print(f'Elements included in more than one structure: {format_ogr_element_list(repeated)}')
    print(f'Elements not included in any structure: {format_ogr_element_list(missing)}')

    print(
        f'Writing {structure_dat} '
        '(open polylines: structure.dat stores their point counts as negative)'
    )
    write_structure_dat(structure_dat, structures, closed=False)

    if output_png or show:
        plot_ogr_structure_conversion(
            ogr_file,
            polygons,
            structures,
            output_png=output_png,
            show=show,
            label_segments=label_segments,
            label_points=label_points,
        )

    return structure_dat


# Format one OGR element group for status output.
def format_ogr_element_group(group):
    return ','.join(str(i) for i in group)


# Format a list of OGR elements, using none for an empty list.
def format_ogr_element_list(elements):
    if not elements:
        return 'none'
    return ','.join(str(i) for i in elements)


# Convert one OGR element group to an ordered point chain.
def points_from_element_group(r, z, group):
    points = []
    n_elements = r.size - 1
    nbreaks = 0

    for elem in group:
        if elem < 1 or elem > n_elements:
            raise ValueError(f'Element {elem} out of range 1:{n_elements}')
        p0 = np.array([r[elem - 1], z[elem - 1]])
        p1 = np.array([r[elem], z[elem]])

        if not points:
            # End the first segment at its shared endpoint with the second.
            if len(group) > 1:
                next_elem = group[1]
                if next_elem < 1 or next_elem > n_elements:
                    raise ValueError(
                        f'Element {next_elem} out of range 1:{n_elements}'
                    )
                next_p0 = np.array([r[next_elem - 1], z[next_elem - 1]])
                next_p1 = np.array([r[next_elem], z[next_elem]])
                if (
                    np.linalg.norm(p0 - next_p0) <= 1e-12
                    or np.linalg.norm(p0 - next_p1) <= 1e-12
                ):
                    p0, p1 = p1, p0
            points.append(p0)
            points.append(p1)
            continue

        last = points[-1]
        if np.linalg.norm(last - p0) <= 1e-12:
            points.append(p1)
        elif np.linalg.norm(last - p1) <= 1e-12:
            points.append(p0)
        else:
            nbreaks += 1
            points.append(p0)
            points.append(p1)

    return _dedupe_consecutive_points(np.asarray(points)), nbreaks


# Remove adjacent duplicate R,Z points from a point chain.
def _dedupe_consecutive_points(points, tolerance=1e-12):
    if points.size == 0:
        return points.reshape(0, 2)

    deduped = [points[0]]
    for point in points[1:]:
        if np.linalg.norm(point - deduped[-1]) > tolerance:
            deduped.append(point)
    return np.asarray(deduped)


# Clean structure.dat points before writing.
def sanitize_structure_points(points, tolerance=1e-12):
    points = _dedupe_consecutive_points(np.asarray(points), tolerance=tolerance)
    if points.shape[0] >= 2 and np.linalg.norm(points[0] - points[-1]) <= tolerance:
        points = points[:-1]
    return points


# Write GOAT/SOLPS structure.dat from point chains.
def write_structure_dat(filename, structures, closed=False):
    with open(filename, 'w') as fid:
        fid.write(f'{len(structures):12d}\n')
        fid.write('$structures\n')

        for i, points in enumerate(structures, start=1):
            points = sanitize_structure_points(points)
            npoints = points.shape[0] if closed else -points.shape[0]
            fid.write(f'Structure    {i}\n')
            fid.write(f'{npoints:12d}\n')
            for r, z in points:
                fid.write(f'{r:20.16f} {z:20.16f}\n')

        fid.write('$end\n')


# Read GOAT/SOLPS structure.dat into point chains.
def read_structure_dat(filename):
    lines = Path(filename).read_text().splitlines()
    if not lines:
        raise ValueError(f'Empty structure.dat file: {filename}')

    nstruct = int(lines[0].split()[0])
    structures = []
    idx = 2
    for _ in range(nstruct):
        if idx >= len(lines):
            raise ValueError(f'Unexpected end of file reading {filename}')

        idx += 1
        npoints_signed = int(lines[idx].split()[0])
        npoints = abs(npoints_signed)
        idx += 1
        points = np.asarray(
            [[float(value) for value in lines[idx + i].split()[:2]] for i in range(npoints)]
        )
        idx += npoints
        structures.append(points)

    return structures

# -------------------------------------------------------------------------------------------------------------------------
# Helper routine to refine psiN for plotting
# JDL
# Refine a psiN grid for plotting on a denser R-Z mesh.
def _refine_psi(g,r,z,fac):
    r2 = np.linspace(g['R'][0],g['R'][-1],fac*g['mw'])
    z2 = np.linspace(g['Z'][0],g['Z'][-1],fac*g['mh'])
    p2 = np.empty((r2.size,z2.size))
    for i in range(r2.size):
        p2[:,i] = calc_psiN(g,r2,z2[i]*np.ones_like(r2))
    return {'r':r2,'z':z2,'psiN':p2}

# -------------------------------------------------------------------------------------------------------------------------
# helper routine to refine xpt guess
# JDL
# Refine an x-point guess by iteratively searching for minimum Bpol.
def _refine_xpt(g,xptStart,drStart,dzStart,tol):
                                
    nIterMax = 15    
    nGrid = 100  # grid dimension (square)
    
    Rmin_eval = g['R'][2] + 1e-3
    Zmin_eval = g['Z'][2] + 1e-3
    Rmax_eval = g['R'][-2] - 1e-3
    Zmax_eval = g['Z'][-2] - 1e-3    
    rGrid = np.empty((nGrid,nGrid))
    zGrid = np.empty((nGrid,nGrid))
    bpolGrid = np.empty((nGrid,nGrid))

    # initialize
    xpt = xptStart.copy()
    dr = drStart
    dz = dzStart
                    
    nIter = 0
    while (xpt['bpx'] > tol) and (nIter < nIterMax):      
        rTest = np.linspace(max((Rmin_eval,xpt['rx']-dr)),min((Rmax_eval,xpt['rx']+dr)),nGrid)
        zTest = np.linspace(max((Zmin_eval,xpt['zx']-dz)),min((Zmax_eval,xpt['zx']+dz)),nGrid)
        for i in range(nGrid):            
            ztmp = zTest[i]*np.ones_like(rTest)
            b = calc_bfield(g,rTest,ztmp)
            rGrid[i,:] = rTest
            zGrid[i,:] = ztmp
            bpolGrid[i,:] = b['Bpol']
        
        # find new minimum and set as error
        ix,jx = np.unravel_index(bpolGrid.argmin(), bpolGrid.shape)
        
        xpt['bpx'] = bpolGrid[ix,jx]
        
        rxLast = xpt['rx']
        zxLast = xpt['zx']          
        dr = np.abs(rGrid[ix,jx] - rxLast)
        dz = np.abs(zGrid[ix,jx] - zxLast)
        
        xpt['rx'] = rGrid[ix,jx]
        xpt['zx'] = zGrid[ix,jx]                
        
        #print(nIter,ix,jx,rx,zx,bpx,dr,dz,err > BpolTol)
        
        nIter += 1        
        
        if nIter >= nIterMax:
            print('Warning: max iteration exceeded for 1st x-point')            
        
    return xpt

# -------------------------------------------------------------------------------------------------------------------------
# Helper routine to find position in table.
# Points off valid grid region will have ierr = True, ir = iz = 0
# JDL
# Find bicubic interpolation cell indices and off-grid flags.
def _calc_interpolation_inds(g,R,Z):
    R, Z = np.broadcast_arrays(
        np.asarray(R, dtype=float),
        np.asarray(Z, dtype=float),
    )
    scalar_input = R.ndim == 0

    r_index = (R - g['R'][0])/g['dR']
    z_index = (Z - g['Z'][0])/g['dZ']
    tol = 64*np.finfo(float).eps*max(g['mw'], g['mh'])

    ierr = (
        ~np.isfinite(r_index)
        | ~np.isfinite(z_index)
        | (r_index < -tol)
        | (r_index > g['mw'] - 1 + tol)
        | (z_index < -tol)
        | (z_index > g['mh'] - 1 + tol)
    )

    r_index = np.where(ierr, 0.0, np.clip(r_index, 0, g['mw'] - 1))
    z_index = np.where(ierr, 0.0, np.clip(z_index, 0, g['mh'] - 1))
    ir = np.minimum(np.floor(r_index).astype(int), g['mw'] - 2)
    iz = np.minimum(np.floor(z_index).astype(int), g['mh'] - 2)

    if scalar_input:
        return {'ierr': bool(ierr), 'ir': int(ir), 'iz': int(iz)}

    return {'ierr':ierr,'ir':ir,'iz':iz}

# -------------------------------------------------------------------------------------------------------------------------
# Simple reading of gfile
#
# Note: 
#   F = R*Btor
#  Jtor(Amp/m2) = R*P'(psi) + FF'(psi)/R
# J.D. Lore
# Read raw EFIT gfile contents without derived interpolation fields.
def readg_g3d_simple(filename):
    with open(filename, "r") as f:
        lines = f.readlines()
    g = {}
    
    ## Line 1
    # This should follow the formatting, but there are many files that do not.
    # All we really need here are mw and mh, so there are a few attempts to get
    # this from files that do not follow the original format.
    # format (6a8,3i4)

    line = lines[0]
    g['line0'] = line    
    if len(line) < 60:
        # strict formatting not followed
        # Try getting two integers from the end
        splitline = line.split()
        g['mw'] = int(splitline[-2])
        g['mh'] = int(splitline[-1])        
    else:
        # Try formatted read
        g['ecase'] = line[0:8]
        g['mw'] = int(line[52:56])
        g['mh'] = int(line[56:60])
            
    fieldwidth = 16
    
    ## Line 2
    # Format 5e16.9
    line = lines[1];
    g['xdim']   = float(line[0*fieldwidth:(0+1)*fieldwidth])  # rdim. Horizontal dim in meter of comp. box
    g['zdim']   = float(line[1*fieldwidth:(1+1)*fieldwidth])  # zdim  Vertical dim in meter of comp. box
    g['rzero']  = float(line[2*fieldwidth:(2+1)*fieldwidth])  # rcentr R in meter of toroidal magnetic field bcentr
    g['rgrid1'] = float(line[3*fieldwidth:(3+1)*fieldwidth])  # rleft Min R in meter of comp box
    g['zmid']   = float(line[4*fieldwidth:(4+1)*fieldwidth])  # zmid  Z in center of grid in m

    ## Line 3
    # Format 5e16.9
    line = lines[2];
    g['rmaxis'] = float(line[0*fieldwidth:(0+1)*fieldwidth]) # R of magnetic axis in meter
    g['zmaxis'] = float(line[1*fieldwidth:(1+1)*fieldwidth]) # Z of magnetic axis in meter
    g['ssimag'] = float(line[2*fieldwidth:(2+1)*fieldwidth]) # simag Poloidal flux at mag. axis in Weber/rad
    g['ssibry'] = float(line[3*fieldwidth:(3+1)*fieldwidth]) # sibry Poloidal flux at the plasma boundary in Weber/rad
    g['bcentr'] = float(line[4*fieldwidth:(4+1)*fieldwidth]) # Vacuum toroidal mag field in Tesla at RCENTR        

    ## Line 4
    # Some files have empty lines for 4 and 5
    # Format 5e16.9
    line = lines[3];
    if line.strip() == "":
        g['cpasma'] = []
    else:
        g['cpasma'] = float(line[0*fieldwidth:(0+1)*fieldwidth]) # Plasma current in Ampere
    # remaining data is redundant or meaningless (simag,xdum,rmaxis,xdum)

    # Line 5
    # Format 5e16.9
    line = lines[4];
    # all data is redundant or meaningless (zmaxis,xdum,sibry,xdum,xdum)

    ## Read profiles 
    iline = 5     
    
    # Poloidal current function in m-T. F = R*Bt
    array = []      
    icount = 0
    while icount < g['mw']:
        line = lines[iline]
        nfields = len(line) // fieldwidth
        icount2 = 0
        while icount2 < nfields:
            array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
            icount2 += 1
            icount += 1
        iline += 1
    g['fpol'] = np.array(array)

    # Plasma pressure in Nt/m^2 on uniform flux grid
    array = []      
    icount = 0
    while icount < g['mw']:
        line = lines[iline]
        nfields = len(line) // fieldwidth
        icount2 = 0
        while icount2 < nfields:
            array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
            icount2 += 1
            icount += 1
        iline += 1
    g['pres'] = np.array(array)    

    # FF'(psi) in (mT)^2/(Wb/rad) on uniform flux grid
    array = []      
    icount = 0    
    while icount < g['mw']:
        line = lines[iline]
        nfields = len(line) // fieldwidth
        icount2 = 0
        while icount2 < nfields:
            array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
            icount2 += 1
            icount += 1
        iline += 1
    g['ffprim'] = np.array(array)    

    # P'(psi) in (Nt/m^2)/(Wb/rad) on uniform flux grid
    array = []      
    icount = 0
    while icount < g['mw']:
        line = lines[iline]
        nfields = len(line) // fieldwidth
        icount2 = 0
        while icount2 < nfields:
            array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
            icount2 += 1
            icount += 1
        iline += 1
    g['pprime'] = np.array(array)    
    
    # % Poloidal flux in Weber/rad on the rectangular grid points
    array = []      
    icount = 0
    while icount < g['mw']*g['mh']:
        line = lines[iline]
        nfields = len(line) // fieldwidth
        icount2 = 0
        while icount2 < nfields:
            array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
            icount2 += 1
            icount += 1
        iline += 1
    g['psirz'] = np.reshape(np.array(array),(g['mw'],g['mh']),order='F')

    # q values on uniform flux grid from axis to boundary
    array = []
    icount = 0
    while icount < g['mw'] and iline < len(lines):
        line = lines[iline]
        nfields = len(line) // fieldwidth
        icount2 = 0
        while icount2 < nfields:
            array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
            icount2 += 1
            icount += 1
        iline += 1
    g['qpsi'] = np.array(array)

    # file ends here in some cases
    if g['qpsi'].size == g['mw']:
        # Format 2i5
        line = lines[iline]
        splitline = line.split()
        g['nbdry'] = int(splitline[0])  # nbbbs number of boundary pts
        g['limitr'] = int(splitline[1]) # number of limiter pts              

        # rbbs, zbbs
        array = []      
        icount = 0
        while icount < 2*g['nbdry']:                        
            line = lines[iline]
            nfields = len(line) // fieldwidth
            icount2 = 0
            while icount2 < nfields:
                array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
                icount2 += 1
                icount += 1
            iline += 1
        g['bdry'] = np.reshape(np.array(array),(2,g['nbdry']),order='F')
        g['rbdry'] = g['bdry'][0,:]
        g['zbdry'] = g['bdry'][1,:]
        
        # rlim, zlim
        array = []      
        icount = 0
        while icount < 2*g['limitr']:            
            line = lines[iline]
            nfields = len(line) // fieldwidth
            icount2 = 0
            while icount2 < nfields:
                array.append(float(line[icount2*fieldwidth:(icount2+1)*fieldwidth]))
                icount2 += 1
                icount += 1
            iline += 1
        g['lim'] = np.reshape(np.array(array),(2,g['limitr']),order='F')
        if g['lim'].max() > 100:
            printf('Warning: lim seems to be in [cm], converting to [m]')    
            g['lim'] = g['lim']/100;
        g['rlim'] = g['lim'][0,:]
        g['zlim'] = g['lim'][1,:]            
    else:
        g['nbdry'] = 0
        g['limitr'] = 0
        g['lim'] = []
        g['rlim'] = []
        g['zlim'] = []
        g['bdry'] = []
        g['rbdry'] = []
        g['zbdry'] = []
        
    return g

# -------------------------------------------------------------------------------------------------------------------------
# RK4 integration step with parallel distance as integration variable
#
# JDL
# Integrate fieldline equations with fixed RK4 steps in parallel distance.
def _rk4_fixed_step_integrate_dl(y0,x0,dx,nsteps,g):
    yout = np.full((nsteps+1,y0.size),np.nan)
    xout = np.full((nsteps+1,),np.nan)
    yout[0,] = y0
    xout[0] = x0

    y = y0
    x = x0
    for i in range(nsteps):
        dydx = _fl_derivs_dl_gfile(y,g)
        if np.isnan(dydx).any():
            ierr = True
            iLastGood = i
            return {'yout':yout,'xout':xout,'ierr':ierr,'iLastGood':iLastGood}

        ytmp = _rk4_core_dl(y,dydx,dx,g)
        if np.isnan(ytmp).any():
            ierr = True
            iLastGood = i
            return {'yout':yout,'xout':xout,'ierr':ierr,'iLastGood':iLastGood}

        x = x + dx

        yout[i+1,] = ytmp
        xout[i+1] = x
        y = ytmp

    ierr = False
    iLastGood = nsteps
    return {'yout':yout,'xout':xout,'ierr':ierr,'iLastGood':iLastGood}
                
# -------------------------------------------------------------------------------------------------------------------------
# RK4 core fieldline following with parallel distance as integration variable
#
# JDL
# Advance one RK4 fieldline step in parallel distance.
def _rk4_core_dl(y,dydx0,dx,g):    
    d1 = dx*dydx0
    dydx = _fl_derivs_dl_gfile(y + d1/2,g)
    if any(np.isnan(dydx)):
        return np.full(y.size,np.nan)
    d2 = dx*dydx
    dydx = _fl_derivs_dl_gfile(y + d2/2,g)
    if any(np.isnan(dydx)):
        return np.full(y.size,np.nan)
    d3 = dx*dydx
    dydx = _fl_derivs_dl_gfile(y + d3,g)
    if any(np.isnan(dydx)):
        return np.full(y.size,np.nan)
    d4 = dx*dydx
    
    return y + (d1 + 2*d2 + 2*d3 + d4)/6
    
# -------------------------------------------------------------------------------------------------------------------------
# Derivative function for fieldline following with parallel distance as integration variable
#
# JDL
# Evaluate fieldline derivatives dR/dl, dphi/dl, and dZ/dl.
def _fl_derivs_dl_gfile(RPZ,g):
    b = calc_bfield(g,RPZ[0::3],RPZ[2::3])
    df = np.empty((RPZ.size,))
    df[0::3] = b['Br']/b['Btot'] # dR/dl
    df[1::3] = b['Bt']/(RPZ[0::3]*b['Btot']) # dphi/dl
    df[2::3] = b['Bz']/b['Btot'] # dZ/dl
    return df


# -------------------------------------------------------------------------------------------------------------------------
# Calculate bicubic matrix cij such that bicubic interpolation 
#     z(t,u) = sum(i=0:3, sum(j=0:3, cij*ti*uj))
# where
#     t = (x - xi)/(xi+1 - xi)
#     u = (y - yj)/(yj+1 - yj)
# are the relative points on the rectilinear grid. 
# 
# To evaluate z inside of a grid cell, dz/dx, dz/dy, and dz/dxdy are 
# required at each vertex. We use central differences internally and
# second-order one-sided differences on the grid edges, allowing all cells to
# be evaluated while preserving div(B) = 0.
#
# Note: ip_sign = -sign(g.Ip) is ****NOT**** applied to the psirz grid here
#
# Since the bicubic matrix  can be inverted analytically, we use the 
# inverted matrix coefficients directly. 
# 
# J.D. Lore
# Build inverse bicubic coefficients for psirz interpolation.
def _get_psi_bicub_coeffs_inv(g):

    nR = g['mw']
    nZ = g['mh']
    dR = g['dR']
    dZ = g['dZ']
    if nR < 3 or nZ < 3:
        raise ValueError('bicubic interpolation requires at least 3 R and Z points')

    psi = np.asarray(g['psirz'])
    if psi.shape != (nR, nZ):
        raise ValueError(
            f'psirz shape {psi.shape} does not match ({nR}, {nZ})'
        )

    dpsidr = np.empty((nR, nZ))
    dpsidz = np.empty((nR, nZ))
    d2psidrdz = np.empty((nR, nZ))

    # Centered differences internally and second-order one-sided differences
    # on edges.
    dpsidr[1:-1, :] = (psi[2:, :] - psi[:-2, :])/(2*dR)
    dpsidr[0, :] = (-3*psi[0, :] + 4*psi[1, :] - psi[2, :])/(2*dR)
    dpsidr[-1, :] = (
        3*psi[-1, :] - 4*psi[-2, :] + psi[-3, :]
    )/(2*dR)

    dpsidz[:, 1:-1] = (psi[:, 2:] - psi[:, :-2])/(2*dZ)
    dpsidz[:, 0] = (-3*psi[:, 0] + 4*psi[:, 1] - psi[:, 2])/(2*dZ)
    dpsidz[:, -1] = (
        3*psi[:, -1] - 4*psi[:, -2] + psi[:, -3]
    )/(2*dZ)

    d2psidrdz[:, 1:-1] = (dpsidr[:, 2:] - dpsidr[:, :-2])/(2*dZ)
    d2psidrdz[:, 0] = (
        -3*dpsidr[:, 0] + 4*dpsidr[:, 1] - dpsidr[:, 2]
    )/(2*dZ)
    d2psidrdz[:, -1] = (
        3*dpsidr[:, -1] - 4*dpsidr[:, -2] + dpsidr[:, -3]
    )/(2*dZ)

    pbci = {
        name: np.full((nR, nZ), np.nan)
        for name in [
            'c00', 'c10', 'c20', 'c30',
            'c01', 'c11', 'c21', 'c31',
            'c02', 'c12', 'c22', 'c32',
            'c03', 'c13', 'c23', 'c33',
        ]
    }

    cells = (slice(None, -1), slice(None, -1))
    p00, p10 = psi[:-1, :-1], psi[1:, :-1]
    p01, p11 = psi[:-1, 1:], psi[1:, 1:]
    pr00, pr10 = dpsidr[:-1, :-1], dpsidr[1:, :-1]
    pr01, pr11 = dpsidr[:-1, 1:], dpsidr[1:, 1:]
    pz00, pz10 = dpsidz[:-1, :-1], dpsidz[1:, :-1]
    pz01, pz11 = dpsidz[:-1, 1:], dpsidz[1:, 1:]
    prz00, prz10 = d2psidrdz[:-1, :-1], d2psidrdz[1:, :-1]
    prz01, prz11 = d2psidrdz[:-1, 1:], d2psidrdz[1:, 1:]

    pbci['c00'][cells] = p00
    pbci['c10'][cells] = pr00*dR
    pbci['c20'][cells] = -3*p00 + 3*p10 - 2*pr00*dR - pr10*dR
    pbci['c30'][cells] = 2*p00 - 2*p10 + pr00*dR + pr10*dR

    pbci['c01'][cells] = pz00*dZ
    pbci['c11'][cells] = prz00*dR*dZ
    pbci['c21'][cells] = (
        -3*pz00*dZ + 3*pz10*dZ - 2*prz00*dR*dZ - prz10*dR*dZ
    )
    pbci['c31'][cells] = (
        2*pz00*dZ - 2*pz10*dZ + prz00*dR*dZ + prz10*dR*dZ
    )

    pbci['c02'][cells] = -3*p00 + 3*p01 - 2*pz00*dZ - pz01*dZ
    pbci['c12'][cells] = (
        -3*pr00*dR + 3*pr01*dR - 2*prz00*dR*dZ - prz01*dR*dZ
    )
    pbci['c22'][cells] = (
        9*p00 - 9*p10 - 9*p01 + 9*p11
        + 6*pr00*dR + 3*pr10*dR - 6*pr01*dR - 3*pr11*dR
        + 6*pz00*dZ - 6*pz10*dZ + 3*pz01*dZ - 3*pz11*dZ
        + 4*prz00*dR*dZ + 2*prz10*dR*dZ
        + 2*prz01*dR*dZ + prz11*dR*dZ
    )
    pbci['c32'][cells] = (
        -6*p00 + 6*p10 + 6*p01 - 6*p11
        - 3*pr00*dR - 3*pr10*dR + 3*pr01*dR + 3*pr11*dR
        - 4*pz00*dZ + 4*pz10*dZ - 2*pz01*dZ + 2*pz11*dZ
        - 2*prz00*dR*dZ - 2*prz10*dR*dZ
        - prz01*dR*dZ - prz11*dR*dZ
    )

    pbci['c03'][cells] = 2*p00 - 2*p01 + pz00*dZ + pz01*dZ
    pbci['c13'][cells] = (
        2*pr00*dR - 2*pr01*dR + prz00*dR*dZ + prz01*dR*dZ
    )
    pbci['c23'][cells] = (
        -6*p00 + 6*p10 + 6*p01 - 6*p11
        - 4*pr00*dR - 2*pr10*dR + 4*pr01*dR + 2*pr11*dR
        - 3*pz00*dZ + 3*pz10*dZ - 3*pz01*dZ + 3*pz11*dZ
        - 2*prz00*dR*dZ - prz10*dR*dZ
        - 2*prz01*dR*dZ - prz11*dR*dZ
    )
    pbci['c33'][cells] = (
        4*p00 - 4*p10 - 4*p01 + 4*p11
        + 2*pr00*dR + 2*pr10*dR - 2*pr01*dR - 2*pr11*dR
        + 2*pz00*dZ - 2*pz10*dZ + 2*pz01*dZ - 2*pz11*dZ
        + prz00*dR*dZ + prz10*dR*dZ
        + prz01*dR*dZ + prz11*dR*dZ
    )

    return pbci
