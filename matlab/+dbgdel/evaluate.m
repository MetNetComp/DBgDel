function rates=evaluate(source,target,strategy,solver)
%EVALUATE Check a strategy CSV, a gene/retained table or a gvalue cell array.
if nargin<4, solver='matlab'; end
q=prepare(source,target,solver);
if ischar(strategy) || isstring(strategy)
    strategy=readtable(strategy,'Delimiter',',');
end
if istable(strategy)
    genes=string(strategy.gene); retained=strategy.retained;
else
    genes=string(strategy(:,1)); retained=cell2mat(strategy(:,2));
end
[ok,order]=ismember(string(q.m.genes),genes);
assert(all(ok) && numel(genes)==numel(order) && all(ismember(retained,[0 1])), ...
    'Expected one binary flag per model gene.');
rates=verifyCandidate(q,logical(retained(order)));
end
