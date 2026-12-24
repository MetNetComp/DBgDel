function rates=verifyCandidate(q,kept)
m=q.m; r=q.rules;
v=[kept(:);false(numel(r.inputs),1)];
for i=1:numel(r.inputs)
    args=v(r.inputs{i});
    if r.isAnd(i), state=all(args); else, state=any(args); end
    v(numel(kept)+i)=state;
end
off=r.rx(~v(r.root));
lb=m.lb; ub=m.ub; lb(off)=0; ub(off)=0;
f=zeros(size(lb)); f(q.g)=-1;
x=solveProblem(q.solver,f,m.S,lb,ub);
assert(~isempty(x),'Infeasible strategy.');

lb(q.g)=x(q.g); ub(q.g)=x(q.g);
f(q.g)=0; f(q.p)=1;
y=solveProblem(q.solver,f,m.S,lb,ub);
assert(~isempty(y),'Could not verify minimum production.');
rates=struct('growth',x(q.g),'production',x(q.p),'min_production',y(q.p));
end
