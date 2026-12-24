function rules = compileRules(m)
% Compile gene rules into a directed sequence of Boolean gates without eval.
ng=numel(m.genes);
assert(all(cellfun('isempty',regexp(m.genes,'[()\s]|^(and|or)$','once'))),'Invalid gene ID.');
ids=containers.Map(m.genes,1:ng);
rules.inputs={}; rules.isAnd=[]; rules.rx=[]; rules.root=[];
for i=1:numel(m.grRules)
    tokens=regexp(m.grRules{i},'[^()\s]+|[()]','match');
    if isempty(tokens), continue; end
    pos=1;
    root=parse(1);
    assert(pos>numel(tokens),'Unexpected token in reaction %d.',i);
    rules.rx(end+1,1)=i;
    rules.root(end+1,1)=root;
end
    function value=parse(level)
        if level<3
            ops={'or','and'};
            args=parse(level+1);
            while pos<=numel(tokens) && strcmp(tokens{pos},ops{level})
                pos=pos+1;
                args(end+1)=parse(level+1);
            end
            if numel(args)==1
                value=args(1);
            else
                rules.inputs{end+1}=unique(args);
                rules.isAnd(end+1)=level==2;
                value=ng+numel(rules.inputs);
            end
        else
            assert(pos<=numel(tokens),'Incomplete rule in reaction %d.',i);
            token=tokens{pos}; pos=pos+1;
            if strcmp(token,'(')
                value=parse(1);
                assert(pos<=numel(tokens) && strcmp(tokens{pos},')'),'Unbalanced rule.');
                pos=pos+1;
            else
                assert(isKey(ids,token),'Unknown gene or token %s.',token);
                value=ids(token);
            end
        end
    end
end
