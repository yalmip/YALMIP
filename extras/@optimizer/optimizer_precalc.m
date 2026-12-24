function sys = optimizer_precalc(sys)

% The ordering here is the order in which eliminatevariables appends
% callback values to the supplied parameter vector.
sys.model.evalParameters = [];
for k = 1:numel(sys.model.evalMap)
    map = sys.model.evalMap{k};
    [fixed,index] = ismember(map.variableIndex,sys.model.parameterIndex);
    sys.model.evalMap{k}.parameterPosition = index;
    if all(fixed)
        sys.model.evalParameters = [sys.model.evalParameters;map.computes(:)];
    end
end

sys.model.precalc.newmonomtable = sys.model.monomtable;
sys.model.precalc.rmvmonoms = sys.model.precalc.newmonomtable(:,sys.model.parameterIndex);
sys.model.precalc.newmonomtable(:,sys.model.parameterIndex) = 0;
sys.model.precalc.Qmap = [];
% R2012b...
try    
    powers = sys.model.precalc.newmonomtable;
    [jj,kk] = groupRowsByKey(powers,powers*gen_rand_hash(0,size(powers,2),1));
    sys.model.precalc.S = sparse(kk,1:length(kk),1);
    sys.model.precalc.skipped = setdiff(1:length(kk),jj);    
    sys.model.precalc.blkOneS = blkdiag(1,sys.model.precalc.S');     
catch  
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
sys.model.removethese = find(~any(sys.model.newmonomtable,2));
sys.model.keepingthese = find(any(sys.model.newmonomtable,2));
