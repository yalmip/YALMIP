function [ecosmodel,status,K] = yalmip2ecos(model)

if ~isempty(model.ub)
    [model.F_struc,model.K] = addStructureBounds(model.F_struc,model.K,model.ub,model.lb);
end
[model,status] = normalizeExponentialCone(model);
K = model.K;
if status.problem
    ecosmodel = [];
    return
end
F_struc = model.F_struc;
opts = model.options.ecos;
opts.verbose = model.options.verbose~=0;
if ~isempty(model.binary_variables)
    opts.bool_vars_idx = model.binary_variables;
end
if ~isempty(model.integer_variables)
    opts.int_vars_idx = model.integer_variables;
end

ecosmodel.opts = opts;
ecosmodel.c = full(model.c);
ecosmodel.A = -F_struc(1:K.f,2:end);
ecosmodel.b = full(F_struc(1:K.f,1));
ecosmodel.dims.l = K.l;
ecosmodel.dims.q = K.q(K.q>0);
rows = K.f+1:size(F_struc,1);
if K.e
    % ECOS orders each exponential cone as [x,z,y].
    ecosmodel.dims.e = K.e;
    idx = reshape(K.l+sum(K.q)+(1:3*K.e),3,[]);
    rows(idx) = rows(idx([1 3 2],:));
end
ecosmodel.G = -F_struc(rows,2:end);
ecosmodel.h = full(F_struc(rows,1));
