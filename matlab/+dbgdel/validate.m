function info=validate(source,target)
%VALIDATE Check COBRA fields, gene rules and target selection without solving.
q=prepare(source,target,'matlab');
info=struct('genes',numel(q.m.genes),'reactions',q.originalN, ...
    'reaction',q.m.rxns{q.p},'preset_size',numel(q.pool));
end
