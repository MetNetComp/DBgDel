function result=search(source,target,varargin)
%SEARCH Search and verify growth coupling using MATLAB or CPLEX.
% r = dbgdel.search('e_coli_core','succ_e','Output','runs/core')
ip=inputParser;
positive=@(x)isnumeric(x) && isscalar(x) && isfinite(x) && x>0;
addParameter(ip,'Solver','matlab');
addParameter(ip,'MinGrowth',.001,positive);
addParameter(ip,'MinProduction',.001,positive);
addParameter(ip,'MaxIter',10,@(x)positive(x) && x==fix(x));
addParameter(ip,'Pool',[]);
addParameter(ip,'RandomSize',[],@(x)positive(x) && x==fix(x));
addParameter(ip,'Seed',0,@(x)isnumeric(x) && isscalar(x) && x>=0 && x==fix(x) && x<2^32);
addParameter(ip,'Output','');
parse(ip,varargin{:});
a=ip.Results;
saveFiles=strlength(a.Output)>0;
if saveFiles
    assert(~isfolder(a.Output) && ~isfile(a.Output),'Output already exists.');
end
q=prepare(source,target,a.Solver);
m=q.m; genes=string(m.genes);
if isstruct(source), name='custom'; else, name=char(source); end
pool=q.pool; origin='preset';
if ~isempty(a.RandomSize)
    assert(ismember('Pool',ip.UsingDefaults) && a.RandomSize<=numel(genes),'Invalid random pool options.');
    stream=RandStream('mt19937ar','Seed',a.Seed);
    pool=genes(randperm(stream,numel(genes),a.RandomSize));
    origin=sprintf('random size=%d seed=%d',a.RandomSize,a.Seed);
elseif ~ismember('Pool',ip.UsingDefaults)
    if ischar(a.Pool) || (isstring(a.Pool) && isscalar(a.Pool) && isfile(a.Pool))
        origin=char(a.Pool); pool=dbgdel.readPool(a.Pool);
    else
        origin='provided'; pool=unique(string(a.Pool(:)));
    end
elseif isempty(pool)
    error('Custom model requires Pool (use {} to allow all genes) or RandomSize.');
end
pool=sort(pool(:));
assert(all(ismember(pool,genes)),'Pool contains unknown genes.');
lb=m.lb; ub=m.ub;
lb(find(lb(1:q.originalN)<-9999))=-1000;
ub(find(ub(1:q.originalN)>9999))=1000;
lb(q.g)=max(lb(q.g),a.MinGrowth);
lb(q.p)=max(lb(q.p),a.MinProduction);
n=numel(lb); cost=zeros(n,1); cost(q.g)=-1;
history=zeros(0,5); strategy=table(); status='infeasible';
if all(lb<=ub)
    x=solveProblem(q.solver,cost,m.S,lb,ub);
    if ~isempty(x)
        [A,b,S,f,lb,ub,z]=formulate(q,pool,lb,ub,x(q.g));
        status='iteration_limit';
        for it=1:a.MaxIter
            x=solveProblem(q.solver,f,S,lb,ub,A,b,n);
            if isempty(x), status='exhausted'; break; end
            kept=x(n+(1:numel(genes)))>.5;
            v=verifyCandidate(q,kept);
            history(end+1,:)=[it nnz(~kept) v.growth v.production v.min_production];
            if v.growth>=a.MinGrowth*(1-1e-8) && v.min_production>=a.MinProduction*(1-1e-8)
                status='verified';
                strategy=table(genes,double(kept(:)),'VariableNames',{'gene','retained'});
                break
            end
            off=z(x(z)<.5);
            if isempty(off), status='exhausted'; break; end
            A(end+1,off)=-1; b(end+1,1)=-1;
        end
    end
end
history=array2table(history,'VariableNames',{'iteration','deletions','growth','production','min_production'});
summary=struct('model',name,'target',char(target),'solver',q.solver,'matlab',version, ...
    'status',status,'pool_source',origin,'pool_size',numel(pool),'iterations',height(history), ...
    'settings',struct('min_growth',a.MinGrowth,'min_production',a.MinProduction,'max_iter',a.MaxIter), ...
    'verified_result',NaN);
if strcmp(status,'verified'), summary.verified_result=table2struct(history(end,:)); end
result=struct('summary',summary,'history',history,'strategy',strategy,'pool',pool);
if saveFiles
    [ok,msg]=mkdir(a.Output);
    assert(ok && isempty(msg),'Could not create a new output directory.');
    writetable(history,fullfile(a.Output,'history.csv'));
    writetable(table(pool,'VariableNames',{'Remaining_gene'}),fullfile(a.Output,'pool.csv'));
    if ~isempty(strategy), writetable(strategy,fullfile(a.Output,'strategy.csv')); end
    file=fopen(fullfile(a.Output,'summary.json'),'w','n','UTF-8');
    assert(file>=0,'Cannot write summary.');
    closeFile=onCleanup(@()fclose(file));
    fprintf(file,'%s\n',jsonencode(summary));
end
end
