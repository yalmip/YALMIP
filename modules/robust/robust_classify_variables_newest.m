function [VariableType,F_x,F_w,F_xw,h] = robust_classify_variables_newest(F,h,ops,w);

Dependency = iterateDependance( yalmip('monomtable') | yalmip('getdependence') |  yalmip('getdependenceUser'));
DependsOnw = find(any((Dependency(:,getvariables(w))),2));

h_variables = getvariables(h);
h_w = find(ismember(h_variables,DependsOnw));
if ~isempty(h_w) 
    % If we have Q(x) + w*h(x) we can replace w*h(x) with t and have a
    % quadratic objective, and the linearly parameterized w*h(x) <= t
    % However, if h is quadratic in w such as x^2+2*x*w+w^2 we must move
    % everything to the cone epigraph, otherwise it is not convex in x
    if ~is(h,'compound') && max(degree(h,w)) == 1 && min(degree(h,w)) == 1
        base = getbase(h);
        h0 = base(1);
        base = base(2:end);base = base(:);
        sdpvar t
    
        F = [F,base(h_w(:))'*recover(h_variables(h_w)) <= t];
        base(h_w) = 0;
        h = h0 + base(:)'*recover(h_variables) + t;          
    else
        sdpvar t
        F = [F, h <= t];
        h = t;
    end
    Dependency = iterateDependance(yalmip('monomtable') | yalmip('getdependence') | yalmip('getdependenceUser'));
end

usesW = any(Dependency(:,getvariables(w)),2);
% A user-defined feedback policy depends on w but remains a decision.
adjustable = any(yalmip('getdependenceUser'),2);
usesX = any(Dependency(:,~usesW | adjustable),2);

F_w = [];
F_x = [];
F_xw = [];
for i = 1:length(F)
    Fi = F(i);
    vars = getvariables(Fi);
    if ~any(usesX(vars))
        F_w = F_w + Fi;
    elseif ~any(usesW(vars))
        F_x = F_x + Fi;
    elseif is(Fi,'elementwise') || is(Fi,'equality')
        % Each scalar row can describe a different set, even when the
        % user stacks them in one vector. Keep cone blocks intact.
        p = sdpvar(Fi);
        B = getbase(p);
        B = B(:,2:end);
        inW = any(B(:,usesW(vars)),2);
        inX = any(B(:,usesX(vars)),2);
        if all(inW & inX)
            F_xw = F_xw + Fi;
        else
            eq = is(Fi,'equality');
            F_w = F_w + selectRows(p,inW & ~inX,eq);
            F_x = F_x + selectRows(p,~inW,eq);
            F_xw = F_xw + selectRows(p,inW & inX,eq);
        end
    else
        F_xw = F_xw + Fi;
    end            
end
ops.removeequalities = 0;
[F_x,failure,cause] = expandmodel(F_x,h,ops);
[F_w,failure,cause] = expandmodel(F_w,[],ops);
ops.expandbilinear = 1;
ops.reusemodel = 1; % Might be case x+norm(w)<1, norm(w)<1
[F_xw,failure,cause] = expandmodel(F_xw,h,ops,w);

w_variables = depends(F_w);
% Declared uncertainties missing from the set are free in both directions.
% Eliminate these before classifying auxiliary variables.
free = setdiff(getvariables(w),w_variables);
if ~isempty(free) && ~isempty(F_xw)
    free = intersect(free,depends(F_xw));
    if ~isempty(free)
        F_xw = eliminateFreeDirections(F_xw,free);
    end
end
x_variables = unique([depends(F_x) depends(F_xw) depends(h)]);
x_variables = setdiff(x_variables,w_variables);

% After exanding the conic represntable, we have introduced new variables
Dependency = iterateDependance(yalmip('monomtable') | yalmip('getdependence') | yalmip('getdependenceUser'));

auxiliary = unique([yalmip('extvariables') yalmip('auxvariables')]);
if 1%~isempty(auxiliary)
    DependsOnw = find(any((Dependency(:,getvariables(w))),2));
    DoesNotDependOnw = find(~any((Dependency(:,getvariables(w))),2));
    
    temp = intersect(DependsOnw,x_variables);
    x_variables = setdiff(x_variables,DependsOnw);
    aux_with_w_dependence = temp;  
else
    aux_with_w_dependence = [];   
end

% aux_w_or_w = union(aux_with_w_dependence,w_variables);
% old_w_variables = [];
% while ~isequal(w_variables,old_w_variables);
%     old_w_variables = w_variables;
%     for i = 1:length(F_xw)
%         if all(ismember(depends(F_xw(i)),aux_w_or_w))
%             if ~any(ismember(depends(F_xw(i)),x_variables))
%                 new_w = intersect(depends(F_xw(i)),aux_w_or_w);
%                 w_variables = union(w_variables,new_w);
%                 aux_with_w_dependence = setdiff(aux_with_w_dependence,new_w);
%                 goon = 1;
%             end
%         end
%     end
%     aux_w_or_w = union(aux_with_w_dependence,w_variables);  
% end    

x = recover(x_variables);
w = recover(w_variables);

if ~isempty(F_xw)
    F_xw_scalar =  F_xw(find(is(F_xw,'elementwise') | is(F_xw,'equality')));
    F_xw_multi = F_xw - F_xw_scalar;
else
    F_xw_scalar = [];
    F_xw_multi = F_xw;
end

[MonomTable,Nonlinear] = yalmip('monomtable');
Dependency = yalmip('getdependenceUser');
evar = yalmip('extvariables');
if ~isempty(aux_with_w_dependence) && length(F_xw_scalar)>0
    % Optimize dependency graph
    X = sdpvar(F_xw_scalar);
    Xvar = getvariables(X);
    Xbase = getbase(X);Xbase = Xbase(:,2:end);
    for i = 1:size(Xbase,1)
        used = Xvar(find(Xbase(i,:)));
        if any(Nonlinear(used))
        used = find(any(MonomTable(used,:),1));
        end
        auxUsed = intersect(used,aux_with_w_dependence);
      
        if ~isempty(auxUsed)
            wUsed = intersect(used,w_variables);
            if ~isempty(wUsed)
                Dependency(auxUsed,wUsed) = 1;
            end       
            eUsed = intersect(used,evar);
            if ~isempty(eUsed)
                Dependency(eUsed,auxUsed) = 1;
            end
        end
    end      
end
if ~isempty(aux_with_w_dependence) && length(F_xw_multi) > 0
    for i = 1:length(F_xw_multi)
        used = getvariables(F_xw_multi(i));
        used = find(any(MonomTable(used,:),1));
        auxUsed = intersect((used),aux_with_w_dependence);
        wUsed = intersect((used),w_variables);
        if ~isempty(auxUsed) & ~isempty(wUsed)
            Dependency(auxUsed,wUsed) = 1;
        end
        eUsed = intersect((used),evar);
        if ~isempty(auxUsed) & ~isempty(eUsed)
            Dependency(eUsed,auxUsed) = 1;
        end
    end
end
UserDependency = yalmip('getdependenceUser');
fixed = find(any(UserDependency,2));
Dependency(fixed,:) = UserDependency(fixed,:);
Dependency = iterateDependance(Dependency);

VariableType.Graph = Dependency;
VariableType.x_variables = x_variables;
VariableType.w_variables = w_variables;
VariableType.aux_with_w_dependence = aux_with_w_dependence;

function F = selectRows(p,keep,eq)
if ~any(keep)
    F = [];
    return
end
rows = p(keep);
if isnumeric(rows)
    F = [];
    if any(rows(:)<0) || (eq && any(rows(:)~=0))
        z = sdpvar(1);
        F = lmi([z;-z-1]>=0);
    end
elseif eq
    F = lmi(rows(:)==0);
else
    F = lmi(rows(:)>=0);
end

function F = eliminateFreeDirections(F,free)
% An affine function belongs to a pointed cone for every value on a
% line only if its coefficient along that line vanishes.
p = sdpvar(F);
mt = yalmip('monomtable');
powers = mt(getvariables(p),free);
if any(nonzeros(powers)~=1) || any(sum(powers,2)>1)
    error('YALMIP:NonlinearFreeUncertainty', ...
        'An unconstrained uncertainty must enter the model affinely.');
end
u = recover(free);
C = jacobian(p(:),u);
C = C(:);
F = replace(F,u,0,0);
B = getbase(C);
constant = ~any(B(:,2:end),2);
if any(B(constant,1))
    % A nonzero numeric coefficient makes the robust model infeasible.
    z = sdpvar(1);
    F = lmi([z;-z-1]>=0);
elseif any(~constant)
    scale = full(max(abs(B(~constant,:)),[],2));
    F = F + (C(~constant)./scale == 0);
end

function Graph = iterateDependance(Graph)

Graph = Graph + speye(length(Graph));
Graph0 = double(Graph*Graph ~=0);
while ~isequal(Graph,Graph0)
    Graph = Graph0;
    Graph0 = double(Graph*Graph~=0);  
end
