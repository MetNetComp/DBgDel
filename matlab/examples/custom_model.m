% One unit of growth releases one product. A bypass can consume it.
m.genes = {'G1';'G2';'G3'};
m.mets = {'resource';'product'};
m.rxns = {'input';'growth';'bypass';'EX_product'};
m.grRules = {'';'G1';'G2 or (G1 and G3)';''};
m.S = [1 -1 0 0;0 1 -1 -1];
m.lb = zeros(4,1);
m.ub = 10*ones(4,1);
m.c = [0;1;0;0];
disp(dbgdel.validate(m,'product'));
r = dbgdel.search(m,'product','Pool',{'G1'});
disp(r.strategy);
assert(strcmp(r.summary.status,'verified'));
assert(r.summary.verified_result.min_production==10);
