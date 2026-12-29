function [UncertainModel,Uncertainty,VariableType,ops,failure] = decomposeUncertain(F,h,w,ops)

failure = 0;
% Do we have any uncertainty declarations variables?
[F,w] = extractUncertain(F,w);
if isempty(w)
    error('There is no uncertainty in the model.');   
end

% Partition the model into
% F_x  : Constraints in decision variables only
% F_w  : The uncertainty description
% F_xw : The uncertain constraints
% Note that this analysis might also declare som of the auxiliary variables
% as simple uncertain variables. It might also create a new objective
% function in order to have all uncertainty in the constraints
F = unstackUncertainCones(lmi(F),w);
% Classification and vertex enumeration both use ordinary Lorentz cones.
% Convert before separating the uncertainty set from the robust rows.
F = convertlorentz(F);
F_original = F;
[VariableType,F_x,F_w,F_xw,h] = robust_classify_variables_newest(F,h,ops,w);

if length(F_w)==0
    error('There is no uncertainty description in the model.');
end

if ops.verbose
    dispsilent(ops.verbose,'***** Starting YALMIP robustification module. *********************');
   if length(w)<length(VariableType.w_variables)
       dispsilent(ops.verbose,[' - Detected ' num2str(length(VariableType.w_variables)) ' uncertain variables (' num2str(length(VariableType.w_variables)-length(w)) ' artificial)']);
   else
       dispsilent(ops.verbose,[' - Detected ' num2str(length(w)) ' uncertain variables']);
   end
end

% Integer variables are OK in x, but not in the uncertainty
integervars = [yalmip('binvariables') yalmip('intvariables')];
ind = find(is(F_original,'integer') | is(F_original,'binary'));
if ~isempty(ind)
    integervars = [integervars getvariables(F(ind))];
end
if any(ismember(VariableType.w_variables,integervars))
    error('Uncertain variables cannot be binaries/integers')
end

% Convert quadratic constraints in uncertainty model to SOCPs. This will
% enable us to use duality based removal of uncertainties in linear
% inequalities. We keep information about quadratic expression though, in
% order to use them if possible in 2-norm explicit maximization
F_w = convertquadratics(F_w);
F_w = simplifyConeSections(F_w);

% Auxiliary projection needs the cone types here. Otherwise defer this
% conversion until robustify has substituted fixed uncertainties.
if ~isempty(VariableType.aux_with_w_dependence)
    F_xw = convertquadratics(F_xw);
end

% Export uncertainty model to numerical format
ops.solver = '';
ops.removeequalities = 0;
[aux1,aux2,aux3,Zmodel] = export(F_w-F_w(find(is(F_w,'uncertain'))),[],ops,[],[],1);

if ~isempty(Zmodel)
    if length(Zmodel.c) ~= length(VariableType.w_variables)
        if length(depends(F_w)) == length(VariableType.w_variables)
            error('Some uncertain variables are constrained to a non-supported set.')
        else
            error('Some uncertain variables are unconstrained.')
        end
    end
else
    error('Failed when exporting a model of the uncertainty.')
end

% Opposing inequalities define an affine hull in exactly the same way
% as an explicit equality. Recover it before partitioning or projecting.
Zmodel = recoverUncertaintyEqualities(Zmodel);

% The uncertainty model is in the full w-space. However, it might
% happen that the uncertainty is separable. Find groups of uncertain
% variables that can/should be treated separately.
hasOtherCones = any(Zmodel.K.e) || any(Zmodel.K.p);
if hasOtherCones
    % Keep the entire cone description for the dual filter. The interval
    % and ball classifiers only work with linear, SOC and SDP blocks.
    uncertaintyGroups = {1:numel(Zmodel.c)};
else
    uncertaintyGroups = findSeparate(Zmodel);
end

if ops.verbose
    dispsilent(ops.verbose,[' - Detected ' num2str(length(uncertaintyGroups)) ' independent group(s) of uncertain variables']);
end

% Trying to take care of cases such as norm([x+w;x-w]), i.e. epigraphs with
% uncertainty.
%[F_xw,ops] = prepareforAuxiliaryRemoval(VariableType,F_xw,F_w,ops);
x = recover(VariableType.x_variables);
w = recover(VariableType.w_variables);
ops.robust.forced_enumeration = 0;
switch ops.robust.auxreduce
    case {'none','affine','','projection','enumeration'}
    otherwise
        disp(' ');
        dispsilent(ops.verbose,['The flag ''auxreduce'' is wrong. Turning off removal of auxilliary variables']);
        disp(' ');
        ops.robust.auxreduce = 'none';
end

if ~isempty(VariableType.aux_with_w_dependence)
    if ~strcmp('none',ops.robust.auxreduce)
        dispsilent(ops.verbose,[' - Detected ' num2str(length(VariableType.aux_with_w_dependence)) ' uncertainty dependent auxilliary variables']);
    end
    if strcmp('none',ops.robust.auxreduce)
         dispsilent(ops.verbose,[' - Using possibly conservative approach to deal with uncertainty dependent auxilliary variables.']);
         dispsilent(ops.verbose,[' - (change robust.auxreduce to ''projection'', ''enumeration'' for exact solution.)'])                 
        VariableType.x_variables = unique([VariableType.aux_with_w_dependence(:)' VariableType.x_variables(:)']);
    elseif strcmp('affine',ops.robust.auxreduce)
        % Add linear feedback on all uncertainty dependent auxilliary
        % variables. The new model is dealt with as usual
        dispsilent(ops.verbose,[' - Adding affine feedback on auxilliary variables.'])
        [F_xw,xnew,info] = adjustable(F_xw,w,unique(VariableType.aux_with_w_dependence),uncertaintyGroups,ops,VariableType); 
        dispsilent(ops.verbose,[' - Feedback structure had sparsity ' num2str(info.sparsity) ' and required ' num2str(info.nvars) ' variable(s)'])
        %xnew = [];
        VariableType.x_variables = unique([VariableType.aux_with_w_dependence(:)' VariableType.x_variables(:)' getvariables(xnew)]);
    elseif strcmp('enumeration',ops.robust.auxreduce)
        % Uncertainty model is polytopic, hence enumeration can be used.
        if ~hasOtherCones && ~any(Zmodel.K.s) && ~any(Zmodel.K.q)
            dispsilent(ops.verbose,[' - Using enumeration to deal with uncertainty dependent auxilliary variables']);
            ops.robust.lplp = 'enumeration';
        else
            disp([' - Cannot robustify model exactly with uncertainty dependent auxilliary variables and conic uncertainty']);
            disp([' - Change the option robust.auxreduce to ''projection'', ''affine'' or ''none''.'])
            error('robustification failed');
        end
        % User wants to do enumeration based removal of auxilliary
        % variables, hence we cannot switch later 
        ops.robust.forced_enumeration = 1;
    elseif ~(any(is(F_xw,'sdp')) | any(is(F_xw,'socp'))) | ~isempty(strfind('projection',ops.robust.auxreduce))
        if isequal(ops.robust.auxreduce,'projection')
            dispsilent(ops.verbose,[' - Projecting out auxilliary variables. This can take time...']);
        end
        F_xw = projectOut(F_xw,w,unique(VariableType.aux_with_w_dependence),uncertaintyGroups,ops);        
    else
        dispsilent(ops.verbose,[' - Cannot robustify model exactly with uncertainty dependent auxilliary variables and conic uncertainty']);
        dispsilent(ops.verbose,[' - Change the option robust.auxreduce to ''affine'' or ''none'' to compute conservative solution'])
        error('robustification failed');
    end
end

% Bounded independent intervals are combined into one box below. Avoid
% extracting and scanning a separate copy of the rows for every variable.
if numel(uncertaintyGroups)==numel(Zmodel.c) && Zmodel.K.f==0 && ...
        ~any(Zmodel.K.q) && ~any(Zmodel.K.s)
    A = Zmodel.F_struc(:,2:end);
    if all(any(A>0,1) & any(A<0,1))
        uncertaintyGroups = {1:numel(Zmodel.c)};
    end
end
if hasOtherCones
    separatedZmodel = {Zmodel};
    uncertaintyTypes = {'unclassified'};
else
    separatedZmodel = separateUncertainty(Zmodel,uncertaintyGroups);
    used = depends(F_xw);
    [separatedZmodel, uncertaintyGroups] = convertUncertaintyGroups(separatedZmodel,uncertaintyGroups,VariableType,used);
    [uncertaintyTypes,separatedZmodel,uncertaintyGroups] = classifyUncertainty(separatedZmodel,uncertaintyGroups,w,used);
end

% Misplaced constraints. Really isn't uncertain, but when we expanded an
% uncertain operator, a new auxilliary variable was introduced, but has not
% made dependent on w. Hewnce, it should really be moved. Taken care
% outside now though
% if length(F_xw)>0
%     move = zeros(length(F_xw),1);
%     for i = 1:length(F_xw)
%         if all(ismember(getvariables(F_xw(i)),VariableType.x_variables))
%             move(i) = 1;
%         end
%     end
%     if any(move)
%         F_x = [F_x, F_xw(find(move))];
%         F_xw(find(move))=[];
%     end
% end
            
UncertainModel.F_x = F_x;
UncertainModel.F_xw = F_xw;
UncertainModel.h = h;
Uncertainty.F_w = F_w;
Uncertainty.Zmodel = Zmodel;
Uncertainty.separatedZmodel = separatedZmodel;
Uncertainty.uncertaintyTypes = uncertaintyTypes;
Uncertainty.separatedZmodel = separatedZmodel;
Uncertainty.uncertaintyGroups = uncertaintyGroups;

VariableType.x = recover(VariableType.x_variables);
VariableType.w = recover(VariableType.w_variables);

failure = 0;


function dispsilent(notsilent,text)
if notsilent
    disp(text);
end

function [F,w] = extractUncertain(F,w);
if isempty(w)
    unc_declarations = is(F,'uncertain');
    if any(unc_declarations)
        w = recover(getvariables(sdpvar(F(find(unc_declarations)))));
        F = F(find(~unc_declarations));
    else
        error('There is no uncertainty definition in the model.')
    end
end

function F = simplifyConeSections(F)
% Fixed axes often describe ordinary intervals or balls. Reduce these
% exactly so linear robust counterparts do not need a native cone solver.
remove = false(length(F),1);
added = [];
for k = find(is(F,'expcone') | is(F,'pcone'))'
    G = F(k);
    v = sdpvar(G);
    if size(v,2)~=1
        continue
    end
    if is(G,'expcone')
        yz = v(2:3);
        if ~isnumeric(yz)
            continue
        end
        y = yz(1);
        z = yz(2);
        if y<0 || z<0 || (y>0 && z==0)
            error('YALMIP:EmptyUncertaintySet','The exponential cone section is empty.')
        elseif y==0
            bound = 0;
        elseif abs(z-y)<=y/2
            % Close large axes can have identical rounded logarithms.
            bound = y*log1p((z-y)/y);
        else
            bound = y*(log(z)-log(y));
        end
        added = added + (v(1)<=bound);
    else
        xy = v(1:2);
        if ~isnumeric(xy)
            continue
        elseif any(xy<0)
            error('YALMIP:EmptyUncertaintySet','The power cone section is empty.')
        end
        a = v(end);
        radius = xy(1)^a*xy(2)^(1-a);
        tail = v(3:end-1);
        if numel(tail)==1
            added = added + (-radius<=tail<=radius);
        else
            added = added + cone(tail,radius);
        end
    end
    remove(k) = true;
end
if any(remove)
    F = F(find(~remove)) + added;
end

function model = recoverUncertaintyEqualities(model)

nf = model.K.f;
nl = model.K.l;
if nl<2
    return
end
% Leave independent boxes to the box recognizer. Fixed coordinates
% inside coupled polytopes must be projected out with the other equations.
linear = model.F_struc(nf+(1:nl),2:end);
coupled = find(sum(linear~=0,2)>1);
if isempty(coupled) && nf==0 && size(model.F_struc,1)==nl
    return
end
vars = any(model.F_struc([1:nf nf+coupled' nf+nl+1:end],2:end),1);
rows = nf + find(any(linear(:,vars),2));
if numel(rows)<2
    return
end
% Retain the exact ratios to a pivot in each row. Ordinary division can
% round the two sides of a narrow slab to the same floating-point row.
B = rowRatios(model.F_struc(rows,:));
% The projection only identifies candidates. findDuplicateRows verifies
% every coefficient, including the constant and the sign.
keys = B*sin((1:size(B,2))');
[copies,first] = findDuplicateRows(B,keys,1,numel(rows));
paired = unique(-first(first<0));
% A cycle of comparisons implies equality on every edge. Use only
% exact multiples of w(i)-w(j), so a thin but nonzero gap cannot be
% mistaken for a lower-dimensional uncertainty set.
cycles = comparisonCycles(model.F_struc(rows,:));
if isempty(paired) && isempty(cycles)
    return
end
remove = rows(copies(ismember(abs(first),paired)));
equalities = setdiff(rows([paired(:);cycles(:)]),remove);
keep = true(size(model.F_struc,1),1);
keep([1:nf equalities' remove']) = false;
model.F_struc = [model.F_struc(1:nf,:);model.F_struc(equalities,:);model.F_struc(keep,:)];
model.K.f = nf+numel(equalities);
model.K.l = nl-numel(equalities)-numel(remove);

function cycles = comparisonCycles(A)
cycles = [];
E = A(:,2:end);
rows = find(A(:,1)==0 & sum(spones(E),2)==2 & sum(E,2)==0);
if numel(rows)<3
    return
end
% dmperm on a graph with a structural diagonal partitions the variables
% into strongly connected components. Each row has one edge.
E = E(rows,:)';
[from,~] = find(E<0);
[to,~] = find(E>0);
n = size(E,1);
[order,~,starts] = dmperm(sparse(from,to,1,n,n)+speye(n));
component = zeros(n,1);
component(starts(1:end-1)) = 1;
component(order) = cumsum(component);
cycles = rows(component(from)==component(to));

function B = rowRatios(A)
% Represent each nonzero relative to the magnitude of the last nonzero
% in its row. Reduce the integer significands before separating powers
% of two, so proportional rows have identical ratios at any scale.
[m,n] = size(A);
[r,c,v] = find(A);
pivot = zeros(m,1);
pivot(r) = 1:numel(r);
p = pivot(r);
[f,e] = log2(abs(v));
f = f*flintmax;
g = gcd(f,f(p));
[num,en] = log2(f./g);
[den,ed] = log2(f(p)./g);
s = sign(v);
B = sparse([r;r;r],[c;c+n;c+2*n],[s.*num;s.*den;s.*(e-e(p)+en-ed)],m,3*n);

function groups = findSeparate(model)

n = size(model.F_struc,2)-1;
if any(model.K.s)
    groups = {1:n};
    return
end

% Variables in one linear row or one cone belong to the same component.
% Link them to one representative per block. A dense constraint then
% needs only one edge per variable, even for a large simplex.
[rows,vars] = find(model.F_struc(:,2:end));
rows = rows(:);
vars = vars(:);
if any(model.K.q)
    top = model.K.f + model.K.l;
    block = (1:size(model.F_struc,1))';
    for k = 1:numel(model.K.q)
        block(top+(1:model.K.q(k))) = top+1;
        top = top+model.K.q(k);
    end
    rows = block(rows);
end
anchor = zeros(size(model.F_struc,1),1);
anchor(rows) = vars;
edges = sparse(anchor(rows),vars,1,n,n);
[order,~,starts,~] = dmperm(edges + edges' + speye(n));
groups = cell(1,numel(starts)-1);
for i = 1:numel(groups)
    groups{i} = sort(order(starts(i):starts(i+1)-1));
end

function newModels = separateUncertainty(Zmodel,uncertaintyGroups);

for i = 1:length(uncertaintyGroups)
    data = Zmodel.F_struc(:,[1 1+uncertaintyGroups{i}]);
    
    data_f = data(1:Zmodel.K.f,:);
    data_l = data(Zmodel.K.f+1:Zmodel.K.f+Zmodel.K.l,:);
    %data_q = data(Zmodel.K.f+Zmodel.K.l+1:sum(Zmodel.K.q),:);
    %data_s = data(Zmodel.K.f+Zmodel.K.l+1:sum(Zmodel.K.q)+1:end,:);
    
    eqIndex = find(any(data_f(:,2:end),2));
    liIndex = find(any(data_l(:,2:end),2));
    
    newModels{i}.F_struc = [data_f(eqIndex,:);data_l(liIndex,:)];
    newModels{i}.K.f = length(eqIndex);
    newModels{i}.K.l = length(liIndex);
    newModels{i}.K.q = [];
    top = Zmodel.K.f+Zmodel.K.l+1;
    if any(Zmodel.K.q)
        for j = 1:length(Zmodel.K.q)
            data_q = data(top:top+Zmodel.K.q(j)-1,:);
            if nnz(data_q(:,2:end))>0
                newModels{i}.K.q(end+1) = Zmodel.K.q(j);
                newModels{i}.F_struc = [newModels{i}.F_struc;data_q];
            end
            top = top + Zmodel.K.q(j);
        end
    end
    if isempty(newModels{i}.K.q)
        newModels{i}.K.q = 0;
    end
    newModels{i}.K.s = [];
    top = sum(Zmodel.K.q)+Zmodel.K.f+Zmodel.K.l+1;
    if Zmodel.K.s(1)>0
        for j = 1:length(Zmodel.K.s)
            data_s = data(top:top+Zmodel.K.s(j)^2-1,:);
            if nnz(data_s(:,2:end))>0
                newModels{i}.K.s(end+1) = Zmodel.K.s(j);
                newModels{i}.F_struc = [newModels{i}.F_struc;data_s];
            end
            top = top + Zmodel.K.s(j)^2;
        end
    end
    if isempty(newModels{i}.K.s)
        newModels{i}.K.s = 0;
    end
    
   % newModels{i}.K.s = 0;
    newModels{i}.variabletype = Zmodel.variabletype(uncertaintyGroups{i});
end

function [separatedZmodel, uncertaintyGroups] = convertUncertaintyGroups(separatedZmodel,uncertaintyGroups,VariableType,used)

for i = 1:length(separatedZmodel)
    D = separatedZmodel{i}.F_struc;
    group = uncertaintyGroups{i};
    K = separatedZmodel{i}.K;
    n = numel(group)-1;
    if n>0 && K.f==0 && K.l==2*n+1 && K.l==size(D,1) && ...
            ~ismember(VariableType.w_variables(group(end)),used)
        % For t<=k, w+a+t>=0 and -w+b+t>=0 the projection onto w is
        % exactly -k-a<=w<=k+b. Keep t at k to preserve the vertex layout.
        % If a constraint uses t itself, retain the coupled polytope.
        if isequal(D(:,2:end),[sparse(1,n) -1; speye(n) ones(n,1); -speye(n) ones(n,1)])
            k = D(1,1);
            lower = [-k-D(2:n+1,1);k];
            upper = [k+D(n+2:end,1);k];
            I = speye(n+1);
            separatedZmodel{i}.F_struc = [upper -I;-lower I];
            separatedZmodel{i}.K.l = 2*(n+1);
        end
    elseif K.l==1 && K.f==0 && ~any(K.s) && numel(K.q)==1 && K.q>0
        % Project out an unused epigraph t from ||A*w+b|| <= t+c, t <= r.
        % Each independent ball has its own epigraph and variable indices.
        if numel(group)>1 && D(1,end)==-1 && D(2,end)==1 && ...
                ~nnz(D(1:2,2:end-1)) && ~any(D(3:end,end)) && ...
                ~ismember(VariableType.w_variables(group(end)),used)
            D(2,1) = D(2,1)+D(1,1);
            separatedZmodel{i}.F_struc = D(2:end,1:end-1);
            separatedZmodel{i}.K.l = 0;
            uncertaintyGroups{i} = group(1:end-1);
        end
    end
end


function [uncertaintyTypes,separatedZmodel,uncertaintyGroups] = classifyUncertainty(separatedZmodel,uncertaintyGroups,w,used)

for i = 1:length(separatedZmodel)
    uncertaintyTypes{i} = 'unclassified';
end

% Look for simplices, which can be used in Polya
[simplex_members,simplexSum] = find_simplex_models(separatedZmodel);
for i = find(simplex_members)
    uncertaintyTypes{i} = 'simplex';
    separatedZmodel{i}.simplexSum = simplexSum(i);
end

% Look for simple bounds, and them combine them
for i = 1:length(separatedZmodel)
    if strcmp(uncertaintyTypes{i},'unclassified')
        if any(separatedZmodel{i}.K.q > 0) | any(separatedZmodel{i}.K.s > 0)
            simplebounds = 0;
        else
            [aux,lower,upper] = find_simple_variable_bounds(separatedZmodel{i});
            simplebounds = ~isinf(lower) & ~isinf(upper);
        end
        if all(simplebounds)
            if aux.K.l == 0
                if any(lower > upper)
                    error('There are inconsistent bounds in the uncertainty model');
                end
                uncertaintyTypes{i} = 'inf-norm';
                separatedZmodel{i}.lb = lower;
                separatedZmodel{i}.ub = upper;
            end
        end
    end
end

j = find(strcmp(uncertaintyTypes,'inf-norm'));
if length(j)>1
    allBounded = [];
    lb = [];
    ub = [];
    for i = 1:length(j)
        allBounded = [allBounded; uncertaintyGroups{j(i)}(:)];
        lb = [lb;separatedZmodel{j(i)}.lb];
        ub = [ub;separatedZmodel{j(i)}.ub];
    end
    [allBounded,order] = sort(allBounded);
    separatedZmodel{j(1)}.lb = lb(order);
    separatedZmodel{j(1)}.ub = ub(order);
    uncertaintyGroups{j(1)} = allBounded';
    keep = setdiff(1:length(separatedZmodel),j(2:end));
    separatedZmodel = {separatedZmodel{keep}};
    uncertaintyGroups = {uncertaintyGroups{keep}};
    uncertaintyTypes = {uncertaintyTypes{keep}};
end

% Recognize ||A*w+b|| <= d when A is a scaled signed permutation,
% possibly with additional constant rows from a quadratic reformulation.
for i = 1:length(separatedZmodel)
    K = separatedZmodel{i}.K;
    D = separatedZmodel{i}.F_struc;
    if ~strcmp(uncertaintyTypes{i},'unclassified') || any(K.s) || K.l || K.f || ...
            numel(K.q)~=1 || K.q==0 || any(D(1,2:end))
        continue
    end
    A = D(2:end,2:end);
    b = D(2:end,1);
    d = D(1,1);
    [rows,cols,scale] = find(A);
    n = size(A,2);
    if n==0 || numel(scale)~=n || numel(unique(rows))~=n || ...
            any(cols(:)~=(1:n)') || any(abs(scale)~=abs(scale(1)))
        continue
    end
    % FIND traverses columns in variable order. Only rows with no
    % variable coefficient contribute to the constant part of the norm.
    center = -b(rows(:))./scale(:);
    b(rows) = 0;
    offset = norm(b);
    if d<offset
        error('YALMIP:EmptyUncertaintySet','The uncertainty ball is empty.');
    end
    radius = d;
    if offset>0
        radius = sqrt(d-offset)*sqrt(d)*sqrt(1+offset/d);
    end
    uncertaintyTypes{i} = '2-norm';
    separatedZmodel{i}.center = center;
    separatedZmodel{i}.r = radius/abs(scale(1));
end

% Look for quadratic constraints, other than norm models
% A bit redundant code should be integrated with the case above
for i = 1:length(separatedZmodel)
    if strcmp(uncertaintyTypes{i},'unclassified')
        K = separatedZmodel{i}.K;
        if ~any(K.s) && K.l==0 && K.f==0 && isscalar(K.q) && K.q>0
            % 1 single SOCP ||Ax+b|| <= cx+d
            A = separatedZmodel{i}.F_struc(2:end,2:end);
            b = separatedZmodel{i}.F_struc(2:end,1);
            c = separatedZmodel{i}.F_struc(1,2:end);
            d = separatedZmodel{i}.F_struc(1,1);
            if nnz(A'*A-c'*c)
                % Originates in a quadratic constraint
                rhs = c*w(uncertaintyGroups{i}(:))+d;
                lhs = A*w(uncertaintyGroups{i}(:))+b;
                uncertaintyTypes{i} = 'quadratic';                
                separatedZmodel{i}.g = rhs^2-lhs'*lhs;
                if nnz(c)
                    % Squaring loses the orientation of a variable axis.
                    separatedZmodel{i}.cone = [rhs;lhs];
                end
                separatedZmodel{i}.center = [];
                separatedZmodel{i}.r = [];
            end
        end
    end
end

% Recognize the epigraph of norm(w-center,1) only when the extra
% variables do not appear in the constraints being robustified.
wvars = getvariables(w);
for i = 1:numel(separatedZmodel)
    K = separatedZmodel{i}.K;
    D = separatedZmodel{i}.F_struc;
    group = uncertaintyGroups{i};
    n = (numel(group)-1)/2;
    if ~strcmp(uncertaintyTypes{i},'unclassified') || K.f || any(K.q) || any(K.s) || ...
            n<1 || n~=fix(n) || K.l~=2*n+2 || D(1,1)<0 || D(end,1)~=0 || ...
            any(ismember(wvars(group(n+1:end)),used))
        continue
    end
    I = speye(n);
    pattern = [sparse(1,n) -1 sparse(1,n); I sparse(n,1) I; ...
              -I sparse(n,1) I; sparse(1,n) 1 -ones(1,n)];
    center = D(n+2:end-1,1);
    if isequal(D(:,2:end),pattern) && isequal(center,-D(2:n+1,1))
        if D(1,1)==0
            % At radius zero the norm and absolute-value epigraphs
            % must all vanish. The whole lifted box is a single point.
            uncertaintyTypes{i} = 'inf-norm';
            separatedZmodel{i}.lb = [center;zeros(n+1,1)];
            separatedZmodel{i}.ub = separatedZmodel{i}.lb;
        else
            uncertaintyTypes{i} = '1-norm';
            separatedZmodel{i}.r = D(1,1);
            separatedZmodel{i}.center = center;
        end
    end
end

function Fnew = projectOut(F,w,newAuxVariables,uncertaintyGroups,ops)

w_variables = getvariables(w);

Graph = yalmip('getdependence');
aux_and_w = union(newAuxVariables,w_variables);
for i = 1:length(uncertaintyGroups)
    group = w_variables(uncertaintyGroups{i});
    Graph(group,group(1)) = 1;
    Graph(group(1),group) = 1;
end
F_lp = F(find(is(F,'elementwise')));
X = sdpvar(F_lp);
Xvars = getvariables(X);
G = getbase(X);
% Connect only variables that survive the projection graph restriction.
keep = ismember(Xvars,aux_and_w);
[rows,vars] = find(G(:,[false keep(:)']));
ids = Xvars(keep);
vars = ids(vars);
anchor = zeros(size(G,1),1);
anchor(rows) = vars;
edges = sparse(anchor(rows),vars(:),1,size(Graph,1),size(Graph,2));
Graph = Graph + edges + edges';
Graph2 = Graph(aux_and_w,aux_and_w) + speye(numel(aux_and_w));
[aa,~,~,dd] = dmperm(Graph2);
aa = aux_and_w(aa);
commonProjections = {};
for r = 1:length(dd)-1
    comps = dd(r):dd(r+1)-1;
    comps = intersect(aa(comps),newAuxVariables);
    if ~isempty(comps)
        commonProjections{end+1}  = comps;
    end
end

if ops.verbose
    disp([' - * Partitioned these into ' num2str(length(commonProjections)) ' group(s)']);
end

keep = ones(length(F),1);
Fnew = [];
started = 0;
for clique = 1:length(commonProjections)
    F_lp = [];
    for i = 1:length(F)
        F_vars = getvariables(F(i));
        var_w = intersect(F_vars,w_variables);
        var_aux = intersect(F_vars,commonProjections{clique});
        
        if is(F(i),'elementwise')
            if any(ismember(getvariables(F(i)),commonProjections{clique}))
                F_lp = [F_lp, F(i)];
                keep(i) = 0;
                if ~started
                    started = 1;
                    if ops.verbose
                        disp([' - * Performing projections of uncertain graph variables...']);
                    end
                end
            end
        end
    end
    if ~isempty(F_lp)
        X = sdpvar(F_lp);
        [Ab] = getbase(X);
        b = Ab(:,1);
        A = -Ab(:,2:end);
        allVariables = getvariables(X);
        newAuxVariables = intersect(commonProjections{clique},allVariables);
        j = [];
        for i = 1:length(newAuxVariables)
            j(i) = find(allVariables==newAuxVariables(i));
        end
        
        [A,b] = fourierMotzkin(A,b,sort(j));
        A(:,j)=[];
        left = recover(setdiff(allVariables,newAuxVariables));
        X = b-A*left(:);
        Fnew = [Fnew,[[X >= 0] : 'Projected uncertain']];
    end
end
if started & ops.verbose
    d = length(sdpvar(Fnew))-length(sdpvar(F_lp));
    if d>0
    disp([' - * Done with projections (generated ' num2str(d) ' new constraints)']);
    elseif d<0
        disp([' - * Done with projections (actually reduced model with ' num2str(-d) ' constraints)']);
    else
        disp([' - * Done with projections (model size unchanged)']);
    end
end
Fnew = [Fnew,F(find(keep))];

function [A,b] = fourierMotzkin(A,b,dim)
% Brute-force projection through Fourier-Motzkin
for i = dim(:)'
    
    a = A(:,i);
    zero = find(a == 0);
    pos = find(a > 0);
    neg = find(a < 0);
    
    T = spalloc(length(zero) + length(pos)*length(neg),size(A,1),length(zero)+length(pos)*length(neg)*2);
    
    row = 1;
    for j = zero(:)'
        T(row,j) = 1;
        row = row+1;
    end
    for j = pos(:)'
        for k = neg(:)'
            T(row,j) = -a(k);
            T(row,k) = a(j);
            row = row+1;
        end
    end    
    A = T*A;
    b = T*b;
end

function [Fnew,xnew,info] = adjustable(F,w,newAuxVariables,uncertaintyGroups,ops,VariableType)

L = sdpvar(length(recover(newAuxVariables)),length(w),'full');
L = L.*VariableType.Graph(VariableType.aux_with_w_dependence,VariableType.w_variables);
y0 = sdpvar(length(recover(newAuxVariables)),1);
Fnew = replace(F,recover(newAuxVariables),y0+L*w);
xnew = recover([getvariables(y0) getvariables(L)]);
info.nvars = length(getvariables(L));
info.sparsity = length(getvariables(L))/prod(size(L));
