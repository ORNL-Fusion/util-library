function test_gfile_machine_parameters
% Check boundary shape, signed fields and current, and cached gfile refresh.
testDirectory = fileparts(mfilename('fullpath'));
addpath(fullfile(testDirectory,'..','..','bfield_library_jdl','EFIT_routines'));
addpath(fullfile(testDirectory,'..','..','bfield_library_jdl','util'));

% Boundary extrema give a=0.5 m, kappa=1.6 and delta=0.3. The axis and
% boundary centre have different heights; field and current signs are retained.
theta = linspace(0,2*pi,721);
g = struct('mw',65,'mh',65,'xdim',2,'zdim',2,'rgrid1',1,'zmid',0,'rmaxis',2,'zmaxis',0,'ssimag',0,'ssibry',1,'cpasma',-2e6,'fpol',-7*ones(1,65),'rzero',2,'bcentr',-3);
g.bdry = [2+0.5*cos(theta+asin(0.3)*sin(theta));0.1+0.8*sin(theta)];
[rGrid,zGrid] = ndgrid(linspace(1,3,65),linspace(-1,1,65));
g.psirz = ((rGrid-2)/0.5).^2+(zGrid/0.7).^2;
Expected = struct('Rmin',1.5,'Rmax',2.5,'Zmin',-0.7,'Zmax',0.9,'aminor',0.5,'Rgeo',2,'Zgeo',0.1,'kappa',1.6,'epsilon',0.25,'triUpper',0.3,'triLower',0.3,'delta',0.3,'rmaxis',2,'zmaxis',0,'b0Axis',-3,'bTorAxis',-3.5,'ipMA',-2);
Machine = calc_gfile_machine_parameters(g);
names = fieldnames(Expected);
assert(isequal(sort(fieldnames(Machine)),sort(names)));
for iName = 1:numel(names)
    assert(abs(Machine.(names{iName})-Expected.(names{iName})) < 1e-12);
end
g.aminor = 99;
g = postprocess_gfile(g);
for iName = 1:numel(names)
    assert(abs(g.(names{iName})-Expected.(names{iName})) < 1e-12);
end

% A version-10 cache can lack the new fields or contain stale shape values.
% Reading it must refresh those values and retain its flux-surface geometry.
filename = tempname;
cleanup = onCleanup(@() delete([filename,'.mat']));
g.version = 10;
g.aminor = 99;
g = rmfield(g,{'delta','Zgeo','b0Axis','bTorAxis','ipMA'});
g.fluxSurfaceGeometry = struct('marker',123);
save([filename,'.mat'],'g');
g = readg_g3d(filename,0,1);
for iName = 1:numel(names)
    assert(abs(g.(names{iName})-Expected.(names{iName})) < 1e-12);
end
assert(g.fluxSurfaceGeometry.marker == 123);

% Missing or degenerate boundaries have no shape values, but the field can
% still be evaluated from F and the magnetic-axis position.
g.bdry = [];
g = postprocess_gfile(g);
assert(isnan(g.aminor) && isnan(g.delta) && isempty(g.nGW));
assert(isfinite(g.bTorAxis));
g.bdry = [2,2,2;-1,0,1];
Machine = calc_gfile_machine_parameters(g);
assert(isnan(Machine.aminor) && isnan(Machine.kappa));
g = rmfield(g,'bcentr');
g.cpasma = [];
Machine = calc_gfile_machine_parameters(g);
assert(isnan(Machine.b0Axis) && isnan(Machine.ipMA));
assert(isfinite(Machine.bTorAxis));
disp('test_gfile_machine_parameters passed');
end
