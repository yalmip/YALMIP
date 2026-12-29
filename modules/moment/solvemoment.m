function [sol,x_extract,momentsstructure,sosout,Fnew,obj] = solvemoment(F,obj,options,k)
%SOLVEMOMENT Application of Lasserre's moment-method for polynomial programming
%
%   min        h(x)
%   subject to
%              F(x) >= 0,
%
%   [DIAGNOSTIC,X,MOMENT,SOS,Flinear,Objlinear] = SOLVEMOMENT(F,h,options,k)
%
%   diagnostic : Struct with diagnostics
%   x          : Extracted global solutions
%   moment     : Structure with moments, various variables needed to recover solution
%   sos        : SOS decomposition {max t s.t h-t = p0+sum(pi*Fi), pi = vi'*Qi*vi}
%                Each matrix inequality G >= 0 adds matrixTerm{i} =
%                trace(pmatrix{i}*G), where pmatrix = vmatrix'*Qmatrix*vmatrix.
%                Matrix multipliers follow the input matrix inequality order.
%                For additional cones, Qcone contains their dual multipliers
%                in the order of the leading blocks of Flinear.
%                Empty when the solve fails or multipliers are unavailable.
%   Flinear    : The linearized constraints
%   Objlinear  : The linearized objective
%
%   Input
%      F       : SET object with polynomial inequalities and equalities.
%      h       : SDPVAR object describing the polynomial h(x).
%                Variables may be continuous or binary. Encode other
%                finite domains explicitly with polynomial constraints.
%      options : solver options from SDPSETTINGS.
%      k       : Level of relaxation. If empty or not given, smallest possible applied.
%
%   The behaviour of the moment relaxation can be controlled
%   using the fields 'moment' in SDPSETTINGS
%
%      moment.refine      : Perform #refine Newton iterations in extracation of global solutions.
%                           This can improve numerical accuracy of extracted solutions in some cases.
%      moment.extractrank : Try (forcefully) to extract #extractrank global solutions.
%                           This feature should normally not be used and is default 0.
%      moment.rceftol     : Tolerance during Gaussian elimination used in extraction of global solutions.
%                           Default is -1 which means heuristic choice by YALMIP.
%
%   Some of the fields are only used when the moment relaxation is called
%   indirectly from SOLVESDP.
%
%      moment.solver : SDP solver used in moment relxation. Default ''
%      moment.order  : Order of relxation. Default [] meaning lowest possible.
%
%   See also SDPVAR, SET, SDPSETTINGS, SOLVESDP

if nargin ==0
    help solvemoment
    return
end

if nargin<2
    obj=[];
end

if (nargin>=3) & (isa(options,'double') & ~isempty(options))
    help solvemoment
    error('Order of arguments have changed in solvemoment. Update code');
end

if nargin<3 | (isempty(options))
    options = sdpsettings;
end

if strcmp(options.solver,'sparsepop')
    if nargin >= 4        
        sol = solvesdp(F,obj,sdpsettings(options,'sparsepop.relaxorder',k));
    else
        sol = solvesdp(F,obj,options);
    end
    return
end

% Relaxation-order given?
if nargin<4
    k = options.moment.order;
end

% Check for wrong syntax
if ~isempty(F) & ~isa(F,'lmi') & ~isa(F,'constraint')
    error('First argument should be a SET object')
end

if isa(F,'constraint')
    F = lmi(F);
end

% Take care of rational expressions
[F,failure] = expandmodel(F,obj,options);
if failure
    error('Could not expand model (rational functions, min/max etc). Avoid nonlinear operators in moment problems.');
end

[Fnew,obj,M,k,x,u,n,deg,linears,nonlinears,~,isinequality,ulong,momentRows,sdpConstraints] = momentmodel(F,obj,k,1);

% No objective, minimize trace on moment-matrix instead
if isempty(obj)
    obj = trace(M{k+1});
end

% Solve
sol = solvesdp(Fnew,obj,sdpsettings(options,'relax',1));
x_extract = {};
momentsstructure = [];
sosout = [];
% Preserve finite iterates from interrupted or numerically marginal solves.
% A solver selection or model failure can leave stale values in the session.
if ~ismember(sol.problem,[0 3 4 5])
    return
end
if ~isempty(nonlinears)
    values = value(linears);
    if any(~isfinite(values(:)))
        return
    end
    assign(nonlinears,values);
end
if nargout<2
    return
end

% Construct SOS decompositions if the user wants these
if nargout >= 4 && sol.problem == 0 && options.saveduals
    sosout = momentMultipliers(Fnew,obj,u{end},ulong{end},momentRows,isinequality,sdpConstraints);
end

% Get the moment matrices
% M{end} = M_original;
for i = 1:k+1
    moments{i} = relaxdouble(M{i});
    if any(~isfinite(moments{i}(:)))
        return
    end
end

% Extract solutions from the moment matrices.
momentsstructure.moment  = moments;
momentsstructure.x       = x;
momentsstructure.monomials = u{k};
momentsstructure.n       = n;
momentsstructure.d       = max(1,ceil(max(deg)/2));
x_extract = extractsolution(momentsstructure,options);

function sosout = momentMultipliers(Fnew,obj,u,ulong,rows,isinequality,sdpConstraints)
sosout = [];
% Missing duals are represented by NaNs. Check all cone and localizer
% constraint multipliers before constructing any polynomials.
Q = cell(1,max(rows));
for i = 1:numel(Q)
    Q{i} = dual(Fnew(i));
    if isempty(Q{i}) || any(~isfinite(Q{i}(:)))
        return
    end
end
sosout = struct;
if rows(1)>1
    sosout.Qcone = Q(1:rows(1)-1);
end
sosout.t = relaxdouble(obj);
sosout.Q0 = Q{rows(1)};
sosout.v0 = u;
sosout.p0 = u'*sosout.Q0*u;
for i = 1:length(isinequality)
    if rows(i+1)==0
        sosout.Qi{i} = [];
        sosout.vi{i} = [];
        sosout.pi{i} = 0;
        continue
    end
    sosout.Qi{i} = Q{rows(i+1)};
    if isinequality(i)
        sosout.vi{i} = u(1:length(sosout.Qi{i}));
        sosout.pi{i} = sosout.vi{i}'*sosout.Qi{i}*sosout.vi{i};
    else
        sosout.vi{i} = ulong(1:length(sosout.Qi{i}));
        sosout.pi{i} = sosout.Qi{i}'*sosout.vi{i};
    end
end
for i = 1:numel(sdpConstraints)
    % The primal localizer is kron(v*v',G), hence the polynomial matrix
    % paired with G in the certificate is (v kron I)'*Q*(v kron I).
    G = sdpConstraints{i};
    n = size(G,1);
    Qi = Q{rows(1+numel(isinequality)+i)};
    V = kron(u(1:size(Qi,1)/n),speye(n));
    sosout.Qmatrix{i} = Qi;
    sosout.vmatrix{i} = V;
    sosout.pmatrix{i} = V'*Qi*V;
    sosout.matrixTerm{i} = trace(sosout.pmatrix{i}*G);
end
