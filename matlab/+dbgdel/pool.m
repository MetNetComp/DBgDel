function genes = pool(folder,output)
%POOL Intersect strategy CSVs. Default to the 41 bundled tables.
if nargin<1 || isempty(folder), folder=fullfile(dataDir(),'strategies'); end
files = dir(fullfile(folder,'*.csv'));
files = files(~startsWith({files.name},'.'));
assert(~isempty(files),'No strategy CSVs found.');
for i=1:numel(files)
    ids = dbgdel.readPool(fullfile(folder,files(i).name));
    if i==1, genes=ids; else, genes=intersect(genes,ids); end
end
assert(~isempty(genes),'Empty intersection.');
if nargin>1
    assert(~isfile(output),'Output already exists.');
    writetable(table(genes,'VariableNames',{'Remaining_gene'}),output);
end
end
