function make_sad_library(mdl, lib)
%MAKE_SAD_LIBRARY  Copy every top-level subsystem of a model into a Simulink library.
%
%   make_sad_library('library', 'SAD_lib')
%
%   Creates SAD_lib.slx in the current folder with a copy of each subsystem found
%   at the top level of MDL (Orbit, Kinematics, Dynamics, Magnetic, SRP, Drag,
%   gravity gradient, Magnetometer, Sun Sensor, ...). Keep slblocks.m in the same
%   folder so the library appears in the Simulink Library Browser.

if nargin < 1 || isempty(mdl), mdl = 'Library_SAD_Project'; end
if nargin < 2 || isempty(lib), lib = 'SAD_lib'; end

load_system(mdl);
if bdIsLoaded(lib), close_system(lib, 0); end
if exist([lib '.slx'], 'file')
    error('make_sad_library:exists', ...
          '%s.slx already exists: delete or rename it first, or edit it directly.', lib);
end

new_system(lib, 'Library');
subs = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'SubSystem');
for k = 1:numel(subs)
    name = get_param(subs{k}, 'Name');
    col = mod(k-1, 4);  row = floor((k-1)/4);              % 4 blocks per row
    pos = [40+col*200, 40+row*140, 160+col*200, 120+row*140];
    add_block(subs{k}, [lib '/' name], 'Position', pos);
end

set_param(lib, 'EnableLBRepository', 'on');   % needed for the Library Browser
save_system(lib);
close_system(lib);
fprintf('make_sad_library: %s.slx created with %d blocks.\n', lib, numel(subs));
end
