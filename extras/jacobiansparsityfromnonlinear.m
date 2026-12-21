function Z = jacobiansparsityfromnonlinear(model,includeLinear)

if nargin == 1
    % IPOPT appends linear constraints, and that sparsity structure should
    % thus be included. KNITRO does not append linears to the structure
    includeLinear = 1;
end

% Each scalar constraint from a cone depends on its entire block. Collect
% those rows once in the same order used by fmincon_con.
K = model.K;
widths = [K.q(:);repmat(3,sum(K.e),1);K.p(:)];
widths = widths(widths > 0);
counts = ones(size(widths));
if any(K.s)
    nConstraints = sdpLayerConstraintCount(model);
    widths = [widths;K.s(:).^2];
    counts = [counts;nConstraints(:)];
end
blocks = cell(numel(widths),1);
if ~isempty(widths)
    top = startofSOCPCone(K);
    for i = 1:numel(widths)
        used = any(model.F_struc(top:top+widths(i)-1,2:end),1);
        blocks{i} = repmat(used,counts(i),1);
        top = top + widths(i);
    end
end
allA = vertcat(model.Anonlinineq,blocks{:},model.Anonlineq);
linear = model.linearindicies;
if size(allA,1) == 0
    Z = sparse(0,numel(linear));
elseif numel(linear) == size(allA,2)
    Z = spones(allA(:,linear));
else
    % A row depends on a decision variable through any of its terms.
    % Use nonnegative patterns so that opposite coefficients cannot cancel.
    Z = spones(spones(allA)*spones(model.deppattern(:,linear)));
end
if includeLinear
    Z = [Z;spones([model.A;model.Aeq])];
end

