function q=prepare(source,target,solver)
[m,q.pool]=dbgdel.loadModel(source);
target=char(target);
id=find(strcmp(m.mets,target));
assert(isscalar(id),'Unknown metabolite %s.',target);
q.originalN=numel(m.rxns);
p=find(strcmp(m.rxns,['EX_' target]));
if isempty(p), p=find(strcmp(m.rxns,['DM_' target])); end
if isempty(p)
    p=q.originalN+1;
    m.S(id,p)=-1;
    m.lb(p)=0; m.ub(p)=999999;
    m.rxns{p}=['auxiliary_' target];
end
q.g=find(m.c);
assert(q.g~=p,'Growth and target reactions must differ.');
q.p=p; q.m=m; q.rules=compileRules(m);
q.solver=validatestring(solver,{'matlab','cplex'});
end
