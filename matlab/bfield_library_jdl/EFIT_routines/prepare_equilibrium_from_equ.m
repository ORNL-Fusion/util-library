function g = prepare_equilibrium_from_equ(filename,axisGuess)
% Prepare a SOLPS/DG EQU file for field and flux-surface calculations.
% Uses read_equ_file_simple from SOLPS-routines and the same bicubic
% interpolation as readg_g3d. axisGuess is an optional [R,Z] in metres;
% the default is the radial grid midpoint at Z=0. The nearest grid extremum
% seeds the axis search. F=btf*rtf is constant because EQU has no F(psi).
% Plasma current and boundary shape are not supplied. No file is written.
% g = prepare_equilibrium_from_equ('dg.equ');
% g = postprocess_gfile_geometry(g);

%% Read the uniform rectangular flux grid
Equ = read_equ_file_simple(filename);
r = Equ.r;
z = Equ.z;
% The simple reader retains the boundary-relative flux stored in EQU.
psi = Equ.psi+Equ.psib;
dr = (r(end)-r(1))/(numel(r)-1);
dz = (z(end)-z(1))/(numel(z)-1);
if min(numel(r),numel(z)) < 3 || dr <= 0 || dz <= 0 || any(~isfinite(r)) || any(~isfinite(z)) || any(~isfinite(psi(:))) || any(abs(r-linspace(r(1),r(end),numel(r))) > 1e-3*dr) || any(abs(z-linspace(z(1),z(end),numel(z))) > 1e-3*dz)
    error('prepare_equilibrium_from_equ:InvalidGrid','EQU interpolation requires a finite, uniformly spaced R,Z grid')
end
if ~isfinite(Equ.btf*Equ.rtf) || Equ.btf == 0 || Equ.rtf <= 0
    error('prepare_equilibrium_from_equ:InvalidField','EQU requires a nonzero reference field and positive reference radius')
end
if nargin < 2 || isempty(axisGuess)
    axisGuess = [(r(1)+r(end))/2,0];
end
if numel(axisGuess) ~= 2 || any(~isfinite(axisGuess))
    error('prepare_equilibrium_from_equ:InvalidGuess','axisGuess must be a finite [R,Z] pair in metres')
end

%% Select the grid extremum nearest the axis guess
% An axis is a local flux extremum, whereas an X point is a saddle.
% Either sign of the tabulated poloidal flux is allowed.
center = psi(2:end-1,2:end-1);
isMinimum = true(size(center));
isMaximum = true(size(center));
isDifferent = false(size(center));
for i = -1:1
    for j = -1:1
        if i ~= 0 || j ~= 0
            neighbor = psi(2+i:end-1+i,2+j:end-1+j);
            isMinimum = isMinimum & center <= neighbor;
            isMaximum = isMaximum & center >= neighbor;
            isDifferent = isDifferent | center ~= neighbor;
        end
    end
end
[ir,iz] = find((isMinimum | isMaximum) & isDifferent);
if isempty(ir)
    error('prepare_equilibrium_from_equ:NoExtremum','No interior flux extremum found in the EQU grid')
end
[~,k] = min((r(ir+1)-axisGuess(1)).^2+(z(iz+1)-axisGuess(2)).^2);
direction = 2*double(isMinimum(ir(k),iz(k)))-1;
ir = ir(k)+1;
iz = iz(k)+1;

%% Prepare the shared field interpolation with constant F=btf*rtf
% Current remains unspecified; field orientation follows bfield_equ_bicub.
g.mw = numel(r);
g.mh = numel(z);
g.xdim = r(end)-r(1);
g.zdim = z(end)-z(1);
g.rgrid1 = r(1);
g.zmid = (z(1)+z(end))/2;
g.psirz = psi;
g.rmaxis = r(ir);
g.zmaxis = z(iz);
g.ssimag = psi(ir,iz);
g.ssibry = Equ.psib;
g.rzero = Equ.rtf;
g.bcentr = Equ.btf;
g.cpasma = [];
g.fpol = repmat(Equ.btf*Equ.rtf,1,g.mw);
g.equ_file = filename;
g = postprocess_gfile(g);
g.ip_sign = sign(Equ.btf);

%% Refine the axis in grid-cell units near the selected extremum
% Minimizing signed flux avoids convergence to a saddle of |grad psi|^2.
origin = [g.r(ir),g.z(iz)];
spacing = [dr,dz];
psi0 = psi(ir,iz);
localPsi = psi(ir-1:ir+1,iz-1:iz+1)-psi0;
scale = max(abs(localPsi(:)));
options = optimset('TolX',1e-9,'TolFun',1e-12,'MaxIter',500,'Display','off');
[u,~,exitflag] = fminsearch(@axis_flux,[0,0],options);
% Positive curvature in both directions confirms an O point, not a saddle.
h = 0.01;
f0 = axis_flux(u);
hrr = (axis_flux(u+[h,0])-2*f0+axis_flux(u-[h,0]))/h^2;
hzz = (axis_flux(u+[0,h])-2*f0+axis_flux(u-[0,h]))/h^2;
hrz = (axis_flux(u+[h,h])-axis_flux(u+[h,-h])-axis_flux(u+[-h,h])+axis_flux(u+[-h,-h]))/(4*h^2);
if exitflag <= 0 || any(abs(u) >= 1.9) || any(~isfinite([f0,hrr,hzz,hrz])) || hrr <= 0 || hzz <= 0 || hrr*hzz <= hrz^2
    error('prepare_equilibrium_from_equ:AxisNotFound','Could not locate a magnetic axis; supply axisGuess near the plasma core')
end
axisPosition = origin+spacing.*u;
g.rmaxis = axisPosition(1);
g.zmaxis = axisPosition(2);
g.ssimag = g.ip_sign*calc_psi(g,g.rmaxis,g.zmaxis);
if ~isfinite(g.ssibry) || g.ssimag == g.ssibry
    error('prepare_equilibrium_from_equ:InvalidFlux','EQU axis and separatrix fluxes must be finite and distinct')
end
Machine = calc_gfile_machine_parameters(g);
names = fieldnames(Machine);
for iName = 1:numel(names)
    g.(names{iName}) = Machine.(names{iName});
end

    function value = axis_flux(u)
        % Restrict refinement to two cells around the selected grid extremum.
        point = origin+spacing.*u;
        if any(abs(u) > 2) || point(1) <= r(1) || point(1) >= r(end) || point(2) <= z(1) || point(2) >= z(end)
            value = inf;
            return
        end
        value = direction*(g.ip_sign*calc_psi(g,point(1),point(2),1)-psi0)/scale;
    end
end
