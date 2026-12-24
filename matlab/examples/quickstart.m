% Run from the repository or MATLAB archive root after addpath('matlab').
disp(dbgdel.datasets());
r = dbgdel.search('e_coli_core','succ_e','Output','runs/matlab-core');
disp(r.summary);
if strcmp(r.summary.status,'verified')
    disp(dbgdel.evaluate('e_coli_core','succ_e',r.strategy));
end
