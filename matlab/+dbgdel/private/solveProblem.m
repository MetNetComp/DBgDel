function x=solveProblem(solver,f,S,lb,ub,A,b,n)
% Continuous flux variables precede all binary variables.
rhs=zeros(size(S,1),1);
integer=nargin==8;
if strcmp(solver,'cplex')
    opts=cplexoptimset('cplex');
    opts.threads=1;
    if integer
        opts.mip.tolerances.integrality=1e-12;
        opts.mip.tolerances.mipgap=0;
        types=[repmat('C',1,n),repmat('B',1,numel(f)-n)];
        [x,~,flag,out]=cplexmilp(f,A,b,S,rhs,[],[],[],lb,ub,types,[],opts);
    else
        [x,~,flag,out]=cplexlp(f,[],[],S,rhs,lb,ub,[],opts);
    end
elseif integer
    opts=optimoptions('intlinprog','Display','off','RelativeGapTolerance',0);
    if verLessThan('matlab','24.1') && isprop(opts,'IntegerTolerance'), opts.IntegerTolerance=1e-6; end
    [x,~,flag,out]=intlinprog(f,n+1:numel(f),A,b,S,rhs,lb,ub,opts);
else
    opts=optimoptions('linprog','Display','none');
    % An optimum of a relaxation is optimal for the original LP if it
    % satisfies every original bound. Avoid large artificial bounds in simplex.
    scale=1000;
    lo=lb; hi=ub;
    lo(lb < -999)=-Inf; hi(ub > 999)=Inf;
    certified=false;
    if any(lo~=lb | hi~=ub)
        [x,~,flag,out]=linprog(f,[],[],S,rhs,scale*lo,scale*hi,opts);
        x=x/scale;
        certified=flag==1 && all(x(lo~=lb)>=lb(lo~=lb)) && all(x(hi~=ub)<=ub(hi~=ub));
    end
    if ~certified
        [x,~,flag,out]=linprog(f,[],[],S,rhs,lb,ub,opts);
    end
end
if flag==-2
    x=[];
elseif flag~=1
    error('dbgdel:solver','Solver exit %d: %s',flag,out.message);
end
end
