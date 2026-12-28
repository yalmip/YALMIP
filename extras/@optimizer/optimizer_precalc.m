function sys = optimizer_precalc(sys)

% The ordering here is the order in which eliminatevariables appends
% callback values to the supplied parameter vector.
sys.model.evalParameters = [];
if ~isempty(sys.model.evalMap)
    position = zeros(1,numel(sys.model.c));
    position(sys.model.parameterIndex) = 1:numel(sys.model.parameterIndex);
    last = numel(sys.model.parameterIndex);
    for k = 1:numel(sys.model.evalMap)
        map = sys.model.evalMap{k};
        index = position(map.variableIndex);
        sys.model.evalMap{k}.parameterPosition = index;
        if all(index)
            position(map.computes) = last+(1:numel(map.computes));
            last = last+numel(map.computes);
            sys.model.evalParameters = [sys.model.evalParameters;map.computes(:)];
        end
    end
end

% Store one factor per nonzero exponent. A single powered parameter
% should not allocate a dense monomial-by-parameter matrix.
fixed = [sys.model.parameterIndex(:);sys.model.evalParameters(:)];
sys.model.rmvmonoms = sys.model.monomtable(:,fixed);
[rows,cols,powers] = find(sys.model.rmvmonoms);
raised = powers~=1;
sys.model.precalc.index1 = sub2ind(size(sys.model.rmvmonoms),rows(raised),cols(raised));
sys.model.precalc.jj1 = cols(raised);
sys.model.precalc.jj2 = cols(~raised);
if any(sum(spones(sys.model.rmvmonoms),2)>1)
    % Only products of distinct parameters require a grouped reduction.
    sys.model.precalc.factorRows = rows;
    sys.model.precalc.powerRows = find(raised);
    sys.model.precalc.index2 = find(~raised);
    sys.model.precalc.aux = ones(numel(rows),1);
else
    sys.model.precalc.factorRows = [];
    sys.model.precalc.powerRows = rows(raised);
    sys.model.precalc.index2 = rows(~raised);
    sys.model.precalc.aux = ones(size(sys.model.rmvmonoms,1),1);
end
sys.model.newmonomtable = sys.model.monomtable;
sys.model.newmonomtable(:,fixed) = 0;
keep = any(sys.model.newmonomtable,2);
sys.model.removethese = find(~keep);
sys.model.keepingthese = find(keep);

% Elimination groups the surviving rows after removing fixed columns.
% Include parameter-only callbacks among the fixed variables here too.
powers = sys.model.newmonomtable(keep,keep);
sys.model.precalc = optimizerMonomialGroups(sys.model.precalc,powers,sys.model.hashCache);
