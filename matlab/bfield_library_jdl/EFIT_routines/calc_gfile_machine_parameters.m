function Machine = calc_gfile_machine_parameters(g)
% Return boundary shape, axis fields and plasma current in metres, tesla and MA.
% Boundary extrema define aminor=(Rmax-Rmin)/2, Rgeo=(Rmax+Rmin)/2,
% Zgeo=(Zmax+Zmin)/2 and kappa=(Zmax-Zmin)/(2*aminor). triUpper and
% triLower use R at the upper/lower Z extrema; delta is their mean.
% These are boundary shape parameters, not a Miller fit. epsilon=aminor/Rgeo.
% rmaxis and zmaxis identify the magnetic axis. b0Axis=bcentr*rzero/rmaxis
% is the vacuum reference field there; bTorAxis=F(axis)/rmaxis includes the
% plasma contribution. ipMA=cpasma/1e6. Fields and current retain gfile signs.
% Missing boundary or reference data give NaN.

names = {'Rmin','Rmax','Zmin','Zmax','aminor','Rgeo','Zgeo','kappa','epsilon','triUpper','triLower','delta','rmaxis','zmaxis','b0Axis','bTorAxis','ipMA'};
Machine = cell2struct(num2cell(nan(size(names))),names,2);
Machine.rmaxis = g.rmaxis;
Machine.zmaxis = g.zmaxis;

% The header field is referenced to rzero; F(0) includes plasma currents.
if isfinite(g.rmaxis) && g.rmaxis > 0
    if isfield(g,'bcentr') && isfield(g,'rzero')
        Machine.b0Axis = g.bcentr*g.rzero/g.rmaxis;
    end
    if isfield(g,'fpol') && ~isempty(g.fpol)
        Machine.bTorAxis = g.fpol(1)/g.rmaxis;
    end
end
if isfield(g,'cpasma') && isscalar(g.cpasma)
    Machine.ipMA = g.cpasma/1e6;
end

% Boundary columns are points; the two rows contain R and Z. Shape
% parameters come from these points, independently of the flux grid.
if isfield(g,'bdry') && size(g.bdry,1) == 2 && size(g.bdry,2) >= 3 && all(isfinite(g.bdry(:)))
    if min(g.bdry(1,:)) > 0 && max(g.bdry(1,:)) > min(g.bdry(1,:)) && max(g.bdry(2,:)) > min(g.bdry(2,:))
        Shape = calc_tokamak_shaping_parameters(g.bdry(1,:),g.bdry(2,:));
        names = {'Rmin','Rmax','Zmin','Zmax','Rgeo','kappa','epsilon','triUpper','triLower'};
        for iName = 1:numel(names)
            Machine.(names{iName}) = Shape.(names{iName});
        end
        Machine.aminor = Shape.a;
        Machine.Zgeo = (Shape.Zmax+Shape.Zmin)/2;
        Machine.delta = (Shape.triUpper+Shape.triLower)/2;
    end
end
end
