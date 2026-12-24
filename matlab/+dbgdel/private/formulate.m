function [A,b,S,f,lb,ub,z]=formulate(q,pool,lb,ub,weight)
% Columns are fluxes, genes, intermediate gates and reaction switches.
m=q.m; r=q.rules;
n=numel(lb); ng=numel(m.genes); nt=numel(r.inputs); nr=numel(r.rx);
N=n+ng+nt+nr; z=(N-nr+1:N)';
f=zeros(N,1); f(q.g)=-1; f(z)=weight;
S=[m.S sparse(size(m.S,1),N-n)];
lb=[lb;double(ismember(string(m.genes),pool));zeros(nt+nr,1)];
ub=[ub;ones(N-n,1)];
A=spalloc(2*nt+4*nr,N,2*sum(cellfun(@numel,r.inputs))+2*nt+8*nr);
b=zeros(size(A,1),1);
for i=1:nt
    in=n+r.inputs{i}; out=n+ng+i; k=numel(in);
    rows=[2*i-1 2*i];
    A(rows,in)=[-ones(1,k);ones(1,k)];
    if r.isAnd(i)
        A(rows,out)=[k;-1]; b(rows(2))=k-1;
    else
        A(rows,out)=[1;-k];
    end
end
for j=1:nr
    i=r.rx(j); rows=2*nt+4*(j-1)+(1:4);
    A(rows,[i n+r.root(j) z(j)])=[0 -1 1;0 1 -1;1 0 -ub(i);-1 0 lb(i)];
end
end
