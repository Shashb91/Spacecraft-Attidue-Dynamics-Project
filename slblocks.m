function blkStruct = slblocks
% Makes SAD_lib.slx appear in the Simulink Library Browser.
% Keep this file in the same folder as SAD_lib.slx, and that folder on the MATLAB path.
Browser.Library = 'Library_SAD_Project';
Browser.Name    = 'SAD project';
blkStruct.Browser = Browser;
end
