function output = callscs(model)
nOriginal = length(model.c);
originalK = model.K;
if ~isempty(model.ub)
    [model.F_struc,model.K] = addStructureBounds(model.F_struc,model.K,model.ub,model.lb);
end
addedBounds = model.K.l-originalK.l;

[model,output,auxiliaryRows] = normalizeExponentialCone(model);
if output.problem
    return
end

% Eliminate in the original row order, before packing the SDP blocks.
reduced = model;
H = 1;
xsol = 0;
if model.options.scs.eliminateequalities && model.K.f
    [reduced,xsol,H,infeasible] = removeequalitiesinmodel(model);
    if infeasible
        output = createOutputStructure(nan(nOriginal,1),[],[],1,model.solver.tag,[],[],0);
        return
    end
end
scsmodel = yalmip2scs(reduced);

if model.options.savedebug
    save scsdebug scsmodel
end

if model.options.showprogress;showprogress(['Calling ' model.solver.tag],model.options.showprogress);end
t = tic;
switch  model.solver.tag
    case 'scs-direct'
         [x_s,y_s,s,info] = scs_direct(scsmodel.data,scsmodel.cones,scsmodel.param);
    otherwise
        if scsmodel.param.gpu == true
            [x_s,y_s,s,info] = scs_gpu(scsmodel.data,scsmodel.cones,scsmodel.param);
        else
            [x_s,y_s,s,info] = scs_indirect(scsmodel.data,scsmodel.cones,scsmodel.param);
        end
end
solvertime = toc(t);

if isempty(x_s)
    Primal = nan(length(model.c),1);
else
    Primal = full(H*x_s+xsol);
end
Dual = [];
if ~isempty(y_s) && (~isfield(model.options,'saveduals') || model.options.saveduals)
    % Map to full format from tril
    Dual = y_s(1:scsmodel.cones.z+scsmodel.cones.l+sum(scsmodel.cones.q));
    if scsmodel.cones.ep
        % SCS places exponential cones after the packed SDP blocks.
        Dual = [Dual;y_s(end-3*scsmodel.cones.ep+1:end)];
    end
    if isfield(scsmodel.cones, 's') && ~isempty(scsmodel.cones.s) && any(scsmodel.cones.s)
        top = 1 + scsmodel.cones.z + scsmodel.cones.l + sum(scsmodel.cones.q);
        for i = 1:length(scsmodel.cones.s)
            n = scsmodel.cones.s(i);
            sdpdual = y_s(top:top + n*(n+1)/2-1,:);
            Z = zeros(n);
            Z(tril(true(n))) = sdpdual;
            Z = (Z + Z')/2;
            ind = find(speye(n));
            Z(ind) = Z(ind)/sqrt(2);
            Dual = [Dual;Z(:)];
            top = top  + n*(n+1)/2;
        end
    end
    if reduced.K.f~=model.K.f
        % Return one multiplier per original equality, including duplicates.
        Dual = recoverEqualityDuals(model.F_struc,model.K,model.c,[],Primal,Dual);
    end
    if ~isempty(Dual)
        Dual(auxiliaryRows) = [];
        Dual(originalK.f+(1:addedBounds)) = [];
    end
end
Primal = Primal(1:nOriginal);

if nnz(scsmodel.data.c)==0 && isequal(info.status,'Unbounded/Inaccurate')
    info.status = 'Infeasible';
end

switch info.status
    case 'Solved'
        problem = 0;
    case 'Infeasible'
        problem = 1;
     case 'Unbounded'
        problem = 2;
    otherwise
        problem = 9;
end

% Save ALL data sent to solver
if model.options.savesolverinput
    solverinput = scsmodel;
else
    solverinput = [];
end

% Save ALL data from the solution?
if model.options.savesolveroutput
    solveroutput.x = x_s;
    solveroutput.y = y_s;
    solveroutput.s = s;
    solveroutput.info = info;
else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(Primal,Dual,[],problem,model.solver.tag,solverinput,solveroutput,solvertime);

function [model,x0,H,infeasible] = removeequalitiesinmodel(model)

% Factor the scaled equations using the same rank checks as the compiler.
[x0,H,A,b] = solveequalities(model.F_struc,model.K,false);
residual = abs(A*x0-b);
scale = max(max(abs(A),[],2),abs(b));
roundoff = 32*eps*(abs(A)*abs(x0)+abs(b));
infeasible = any(residual>1e-8*min(1,scale)+roundoff);
if infeasible
    return
end

% SCS requires at least one row and one column. Keep the original model
% if the equations fix every variable or constitute the whole problem.
if isempty(H) || size(model.F_struc,1)==model.K.f || any(~isfinite(residual))
    H = 1;
    x0 = 0;
    return
end

F = model.F_struc(model.K.f+1:end,:);
model.F_struc = sparse([F*[1;x0] F(:,2:end)*H]);
model.c = full(H'*model.c);
model.K.f = 0;
