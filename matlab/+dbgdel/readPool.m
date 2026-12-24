function genes = readPool(path)
%READPOOL Read one UTF-8 column of retained gene IDs.
rows = readcell(path,'Delimiter',',','Encoding','UTF-8');
assert(size(rows,2)==1 && size(rows,1)>1 && ...
    any(strcmp(rows{1}, {'Remaining_gene','Remaining genes'})), ...
    'Expected a Remaining_gene CSV with at least one gene.');
genes = unique(strtrim(string(rows(2:end,1))));
assert(~any(ismissing(genes) | genes==""),'Missing gene ID.');
end
