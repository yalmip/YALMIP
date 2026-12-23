function [KKTConstraints, details] = kkt(F,h,parametricVariables,ops)
%KKT Create KKT system
%
% [KKTConstraints, details] = kkt(Constraints,Objective,parameters,options)

if ~isempty(F)
    if any(is(F,'sos2'))
        error('SOS2 structures not allowed in KKT');
    end
end

if nargin < 3
    parametricVariables = [];
end

if iscell(parametricVariables)
    newParameters = [];
    for i = 1:length(parametricVariables)
        newParameters = [newParameters;parametricVariables{i}(:)];
    end
    parametricVariables = newParameters;
end

% The relaxation used for export strips explicit domain declarations.
% Preserve those on parameters and reject discrete inner decisions.
parameterDeclarations = [];
if ~isempty(F)
    declared = find(is(F,'integer') | is(F,'binary'));
    if ~isempty(declared)
        parameterDeclarations = subsref(F,struct('type','()','subs',{{declared}}));
        if ~all(ismember(depends(parameterDeclarations),getvariables(parametricVariables)))
            error('YALMIP:kkt:DiscreteDecision','KKT system cannot be derived due to binary or integer decision variables');
        end
    end
end

% sort out tricky cases where the problem is nonlinear in the parameters
% but linear/convex QP in the remaining
nonlinear_parameters = [];
if ~(all(is(F,'linear')) && (isa(h,'double') || is(h,'quadratic') || is(h,'linear')))
    % All monomials 
    nonlinear_parameters = [];
    all_terms = recover(unique([getvariables(F) getvariables(h)]));
    for i = 1:length(all_terms)
        if ~is(all_terms(i),'linear')
           if all(ismember(depends(all_terms(i)),getvariables(parametricVariables)))
               nonlinear_parameters = [nonlinear_parameters all_terms(i)];
           end    
        end
    end        
end

if ~isempty(nonlinear_parameters)
    temporary_parameters = sdpvar(length(nonlinear_parameters),1);
    for i = 1:length(nonlinear_parameters)
        F = replace(F,nonlinear_parameters(i),temporary_parameters(i));
        h = replace(h,nonlinear_parameters(i),temporary_parameters(i));
    end
    parametricVariables  = [parametricVariables(:); temporary_parameters];
end

[aux1,aux2,aux3,model] = export(F,h,sdpsettings('solver','+quadprog','relax',2));
if isempty(model)
    error('KKT system can only be derived for LPs or QPs');
end
if ~ismember(problemclass(model), {'LP', 'Convex QP', 'Nonconvex QP'})
    error('KKT system can only be derived for LPs or QPs');
end
integer_variables = union(yalmip('intvariables'),yalmip('binvariables'));
if ~isempty(integer_variables)
    decisionvariables = setdiff(model.used_variables, getvariables(parametricVariables));
    if ~isempty(intersect(integer_variables, decisionvariables))
         error('YALMIP:kkt:DiscreteDecision','KKT system cannot be derived due to binary or integer decision variables');
    end
end

if nargin < 3
    x = recover(model.used_variables);
    parameters = [];
else
    % Make sure they are sorted    
    parameters = getvariables(parametricVariables);
    x = recover(setdiff(model.used_variables,parameters));
    notparameters = find(ismember(model.used_variables,getvariables(x)));%parameters);
    parameters = setdiff(1:length(model.used_variables),notparameters);
    if ~isempty(parameters)
        y = recover(model.used_variables(parameters));
    end
end

if nargin < 4
    ops = sdpsettings;
end
if isempty(ops)
    ops = sdpsettings;
end

% Unconstrained exports may have a 0-by-0 constraint matrix. Preserve
% the constant and variable columns when selecting empty blocks below.
if isempty(model.F_struc)
    model.F_struc = sparse(0,1+numel(model.c));
end
% Ex==f
E = model.F_struc(1:model.K.f,2:end);
f = -model.F_struc(1:model.K.f,1);
% Ax <= b
A = -model.F_struc(model.K.f+1:model.K.f+model.K.l,2:end);
b = model.F_struc(model.K.f+1:model.K.f+model.K.l,1);
c = model.c;
Q = model.Q;

if ~isempty(b)
    unbounded = b==inf;
    A(unbounded,:) = [];
    b(unbounded) = [];
end
if length(b)>1
    % Sort by RHS so the first copy of each coefficient row is tightest.
    keys = A*randn(size(A,2),1);
    [~,order] = sort(b);
    removed = order(findDuplicateRows(A(order,:),keys(order),1,0));
    if ~isempty(removed)
        if ops.verbose
            disp(['Removed ' num2str(numel(removed)) ' duplicated or redundant inequalities']);
        end
        A(removed,:) = [];
        b(removed) = [];
        keys(removed) = [];
    end

    % An upper and a lower bound form an equality only if every
    % coefficient and the right-hand side are exact opposites.
    [rows,first] = findDuplicateRows(A,keys,1,length(b));
    if ~isempty(rows)
        pair = first<0 & b(rows)==-b(abs(first));
        from = -first(pair);
        moved = [from;rows(pair)];
        if ~isempty(moved)
            if ops.verbose
                disp(['Transferred ' num2str(numel(moved)) ' inequalities to equalities']);
            end
            E = [E;A(from,:)];
            f = [f;b(from)];
            A(moved,:) = [];
            b(moved) = [];
        end
    end
end

if ~isempty(parameters)
    b = b-A(:,parameters)*y;
    f = f-E(:,parameters)*y;
    A(:,parameters) = [];
    E(:,parameters) = [];
    c(parameters) = [];
    Q2 = model.Q(notparameters,parameters);
    c = c + 2*Q2*y;
    Q = Q(notparameters,notparameters);
end

used = find(any(A,2));
if isempty(setdiff(1:size(A,1),used))
    parametricDomain = [];
else
    r = setdiff(1:size(A,1),used);
    parametricDomain = b(r)>=0;
    A(r,:)=[];
    b(r)=[];
end

if isempty(E)
    E = [];
    f = [];
end

any_inequalities = size(A,1)>0;
any_equalities = size(E,1)>0;
Lambda = sdpvar(size(A,1),1); % Ax  <=b
mu     = sdpvar(size(E,1),1); % Ex+f==0

if ops.kkt.dualbounds && any_inequalities
    if ops.verbose
        disp('Starting derivation of dual bounds (can be turned off using option kkt.dualbounds)');
    end
    [U,pL] = derivedualBounds(2*Q,c,A,b,E,f,ops,parametricDomain);
    %[U,pL] = derivedualBoundsParameterFree(2*Q,c,A,b,E,f,ops,parametricDomain);
else
    U = [];
end
KKTConstraints = [];
s = 2*Q*x + c;
if any_inequalities
    %KKTConstraints = [KKTConstraints, complements(b-A*x, Lambda >= 0):'Compl. slackness and primal-dual inequalities'];
    KKTConstraints = [KKTConstraints, complements(Lambda >= 0,b-A*x):'Compl. slackness and primal-dual inequalities'];
    s = s + A'*Lambda;
end
if any_equalities
    KKTConstraints = [KKTConstraints, (E*x == f):'Primal feasible'];
    s = s + E'*mu;
end
if ~isempty(U)
    finU = find(~isinf(U));
    if ~isempty(finU)
        KKTConstraints = [KKTConstraints, (Lambda(finU) <= U(finU)):'Upper bound on duals'];
    end
end
KKTConstraints = [KKTConstraints, (s == 0):'Stationarity'];

if any_inequalities
    s_ = indicators(KKTConstraints(1));
    if ops.kkt.licqcut
        if ops.verbose
            disp('Generating LICQ cuts');
        end
        [Alicq,blicq] = createLICQCut(A);
        KKTConstraints = [KKTConstraints, Alicq*s_ <= blicq];
    end
    
    
    if ops.kkt.minnormdual;
        MinNorm = [0 <= Lambda <= 10000*s_,s == 0];
        ops.kkt.minnormdual = ops.kkt.minnormdual-1;
        parametricInMinNorm = recover(setdiff(depends(MinNorm),depends(Lambda)));
        [kkt2,info2] = kkt(MinNorm,Lambda'*Lambda,parametricInMinNorm,ops);
        kkt2 = [kkt2, [indicators(kkt2(1)) <= 1-[s_;s_]]];
        kkt2 = [kkt2, info2.dual <= 10000];
        KKTConstraints = [KKTConstraints, kkt2];
        details.info2 = info2;
    end
end

% Rows involving only parameters still restrict primal feasibility.
% Keep the complementarity clause first for indicators and LICQ cuts.
if ~isempty(parametricDomain)
    KKTConstraints = [KKTConstraints,parametricDomain];
end

if nnz(Q)>0
    details.info = 'min x''Qx+c''x';
else
    details.info = 'min c''x';
end
if isempty(E)
    details.info = [details.info ' s.t. Ax<=b'];
else
    details.info = [details.info ' s.t. Ax<b, Ex=f'];
end
details.c = c;
details.Q = Q;
details.A = A;
details.b = b;
details.E = E;
details.f = f;
details.dual = Lambda;
details.dualeq = mu;
details.primal = x;
if length(b)>0
    details.inequalities = A*x <= b;
else
    details.inequalities = [];
end
if length(f)>0
    details.equalities = E*x == f;
else
    details.equalities = [];
end
if isempty(U)
    U = repmat(inf,length(b),1);
end
details.dualbounds = U;
if ~isempty(nonlinear_parameters)
    KKTConstraints = replace(KKTConstraints,temporary_parameters,nonlinear_parameters);
    if isa(details.b,'sdpvar')
        details.b =  replace(details.b,temporary_parameters,nonlinear_parameters);
    end   
end
if ~isempty(parameterDeclarations)
    KKTConstraints = [KKTConstraints,parameterDeclarations];
end

function [Alicq,blicq] = createLICQCut(A);
Alicq = ones(1,size(A,1));
blicq = size(A,2);

Atemp = A;
[ii,jj] = sort(sum(A | A,1));
Atemp = Atemp(:,jj);
[ii,jj] = sort(sum(A | A,2));
Atemp = Atemp(jj,:);
for ii = 1:size(Atemp,1)
    rr(ii) = min(find(Atemp(ii,:)));
end
[ii,kk] = sort(rr);
kk = fliplr(kk);
Atemp = Atemp(kk,:);

nel = sum(Atemp|Atemp,2);
top = 1;
while top <= length(nel)
    same = nel == nel(top);
    used_in_first = find(Atemp(top,:));
    oldtop = top;
    while top <= length(nel)-1 && all(ismember(find(Atemp(top+1,:)),used_in_first))
        top = top + 1;
    end
    if length(used_in_first)<size(A,2)
        blicq = [blicq;nnz(used_in_first)];
        e = spalloc(1,size(A,1),0);
        e(jj(kk(oldtop:top)))=1;
        Alicq = [Alicq;e];            
    end
    if  nnz(any(full(Atemp(1:top,:)),1)) < size(A,2)
        blicq = [blicq; nnz(any(full(Atemp(1:top,:)),1))];
        e = spalloc(1,size(A,1),0);
        e(jj(kk(1:top))) = 1;
        Alicq = [Alicq;e];        
    end
    rr=oldtop:top;
    ss = find(nel(rr)==1);
    if ~isempty(ss)
        blicq = [blicq;1];
        e = spalloc(1,size(A,1),0);
        e(jj(kk(rr(ss)))) = 1;
        Alicq = [Alicq;e];       
    end
    top = top + 1;
end




