function path=build_archive()
%BUILD_ARCHIVE Create a self-contained native distribution from the checkout.
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'dist');
if ~isfolder(out), mkdir(out); end
path=fullfile(out,'DBgDel-MATLAB-0.1.1.zip');
tmp=tempname; mkdir(tmp);
cleanup=onCleanup(@()rmdir(tmp,'s'));
files={'matlab','src/dbgdel/data','tests/reference','docs','LICENSE','CITATION.cff','examples'};
for i=1:numel(files)
    dest=fullfile(tmp,files{i});
    if ~isfolder(fileparts(dest)), mkdir(fileparts(dest)); end
    copyfile(fullfile(root,files{i}),dest);
end
copyfile(fullfile(root,'matlab','START.md'),fullfile(tmp,'README.md'));
zip(path,[files {'README.md'}],tmp);
end
