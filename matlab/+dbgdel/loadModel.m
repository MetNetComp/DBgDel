function [m,pool] = loadModel(source)
%LOADMODEL Read a bundled name, a trusted MAT file or a COBRA structure.
if nargin==0, source='e_coli_core'; end
pool=strings(0,1);
if isstruct(source)
    m=source;
else
    name=char(source);
    path=name;
    if any(strcmp(name,{'e_coli_core','iMM904','iML1515'}))
        path=fullfile(dataDir(),[name '.mat']);
        pool=dbgdel.readPool(fullfile(dataDir(),[name '_ex.csv']));
        if strcmp(name,'iML1515')
            tmp=tempname; mkdir(tmp);
            cleanup=onCleanup(@()rmdir(tmp,'s'));
            unzip([path '.zip'],tmp);
            path=fullfile(tmp,[name '.mat']);
        end
    end
    raw=load(path,'-mat');
    fields=fieldnames(raw);
    keep=structfun(@(x)isstruct(x) && isfield(x,'S'),raw);
    assert(nnz(keep)==1,'Expected exactly one COBRA structure.');
    m=raw.(fields{keep});
end
assert(isscalar(m) && all(isfield(m,{'genes','rxns','mets','grRules','S','lb','ub','c'})), ...
    'Missing COBRA model fields.');
for key={'genes','rxns','mets','grRules'}
    k=key{1}; v=m.(k);
    v=string(v(:));
    if ~strcmp(k,'grRules')
        assert(~isempty(v) && all(~ismissing(v) & strlength(v)>0) && ...
            numel(unique(v))==numel(v),'Invalid IDs in %s.',k);
    end
    m.(k)=cellstr(v);
end
n=numel(m.rxns); h=numel(m.mets);
m.S=sparse(double(m.S));
m.lb=double(m.lb(:)); m.ub=double(m.ub(:)); m.c=double(m.c(:));
assert(isequal(size(m.S),[h n]) && all([numel(m.lb) numel(m.ub) numel(m.c) numel(m.grRules)]==n), ...
    'Inconsistent dimensions.');
assert(all(isfinite([nonzeros(m.S);m.lb;m.ub;m.c])) && all(m.lb<=m.ub) ...
    && nnz(m.c)==1 && max(m.c)==1,'Invalid flux bounds or growth objective.');
assert((~isfield(m,'b') || (numel(m.b)==h && ~any(m.b(:)))) && ...
    (~isfield(m,'csense') || all(m.csense(:)=='E')) && ~isfield(m,'C'), ...
    'Only equality balances S*v=0 are supported.');
assert(all(ismember(pool,string(m.genes))),'Invalid preset genes.');
end
