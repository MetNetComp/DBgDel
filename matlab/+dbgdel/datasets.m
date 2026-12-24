function t = datasets()
%DATASETS Inspect included models and preset counts.
model=["e_coli_core";"iMM904";"iML1515"];
counts=zeros(3,4);
for i=1:3
    [m,p]=dbgdel.loadModel(model(i));
    counts(i,:)=[numel(m.genes),numel(m.rxns),numel(m.mets),numel(p)];
end
t=[table(model),array2table(counts,'VariableNames',{'genes','reactions','metabolites','pool'})];
end
