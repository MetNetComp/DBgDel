function path = dataDir()
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
path = fullfile(root,'src','dbgdel','data');
end
