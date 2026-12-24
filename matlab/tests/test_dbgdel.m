function test_dbgdel(solver)
%TEST_DBGDEL End-to-end tests and checks against archived MATLAB strategies.
if nargin==0, solver='matlab'; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
tmp=tempname; mkdir(tmp);
clean=onCleanup(@()rmdir(tmp,'s'));
models=dbgdel.datasets();
assert(isequal(models.pool,[23;195;267]));
assert(numel(dbgdel.pool([],fullfile(tmp,'intersection.csv')))==11);
folder=fullfile(tmp,'core');
r=dbgdel.search('e_coli_core','succ_e','Solver',solver,'Output',folder);
assert(strcmp(r.summary.status,'verified'));
disp(r.history);
assert(all(ismember(r.pool,r.strategy.gene(r.strategy.retained==1))));
assert(strcmp(jsondecode(fileread(fullfile(folder,'summary.json'))).status,'verified'));
rates=dbgdel.evaluate('e_coli_core','succ_e',fullfile(folder,'strategy.csv'),solver);
assert(abs(rates.min_production-r.history.min_production(end))<1e-7);
failed=false;
try
    dbgdel.search('e_coli_core','succ_e','Solver',solver,'Output',folder);
catch err
    failed=contains(err.message,'already exists');
end
assert(failed);
m=dbgdel.loadModel();
r=dbgdel.search(m,'succ_e','Pool',fullfile(tmp,'intersection.csv'),'Solver',solver);
disp(r.history);
assert(numel(r.pool)==11 && strcmp(r.summary.status,'verified'));
r=dbgdel.search(m,'succ_e','RandomSize',5,'Seed',42,'MinGrowth',1e6,'Solver',solver);
assert(numel(r.pool)==5 && strcmp(r.summary.status,'infeasible'));
cases={
    'iMM904','pnto__R_c','pantothenate',0.11759843664638313,0.10256935640215678
    'iMM904','succ_e','succinate',0.12154535543247671,7.578760261715017
    'iML1515','btn_c','biotin',0.1492874849896256,0.1313236472770809
    'iML1515','ribflv_c','riboflavin',0.12119209236482065,0.11993957209023333};
for i=1:size(cases,1)
    ref=load(fullfile(root,'tests','reference',[cases{i,3} '_Strategy.mat']));
    v=dbgdel.evaluate(cases{i,1},cases{i,2},ref.gvalue,solver);
    err=abs([v.growth v.min_production]-[cases{i,4:5}]);
    fprintf('%s %s errors %.3g %.3g\n',solver,cases{i,3},err);
    assert(all(err<1e-7));
end
fprintf('PASS %s\n',solver);
end
