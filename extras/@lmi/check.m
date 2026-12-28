function [pres,dres] = check(F)
% CHECK(F)  Displays/calculates constraint residuals on constraint F
%
% [pres,dres] = check(F)
%
% pres : Primal constraint residuals
% dres : Dual constraint residuals
%
% If no output argument is supplied, tabulated results are displayed
%
% Primal constraint residuals are calculated as:
%
%  Semidefinite constraint F(x)>=0 : min(eig(F))
%  Element-wise constraint F(x)>=0 : min(min(F))
%  Equality constraint F==0        : -max(max(abs(F)))
%  Second order cone t>=||x||      : t-||x||
%  Rotated cone 2xy>=||z||^2       : 2xy-||z||^2, also check x,y>=0
%  Exponential cone constraint     : x(3) - exp(x(1)/x(2))*x(2)
%  Integrality constraint on x     : -max(abs(x-round(x)))
%  Binary constraint on x          : -max(min(abs(x),abs(x-1)))
%  Sum-of-square constraint        : Minus value of largest (absolute value) coefficient 
%                                   in the polynomial p-v'*v
%
% Dual constraints are evaluated similarily.
%
%    See also   SOLVESDP, SOLVESOS, SOSD, DUAL

% Check if solution avaliable
currsol = evalin('caller','yalmip(''getsolution'')');
if isempty(currsol)
    disp('No solution available.')
    return
end

F = flatten(F);
nlmi = length(F.LMIid);
spaces = ['                                    '];
if (nlmi == 0)
    if nargout == 0
        disp('empty LMI')
    else
        pres = [];
        dres = [];
    end 
    return
end

lmiinfo{1} = 'Matrix inequality';
lmiinfo{2} = 'Elementwise inequality';
lmiinfo{3} = 'Equality constraint';
lmiinfo{4} = 'Second order cone constraint';
lmiinfo{5} = 'Rotated Lorentz constraint';
lmiinfo{7} = 'Integer constraint';
lmiinfo{8} = 'Binary constraint';
lmiinfo{9} = 'KYP constraint';
lmiinfo{10} = 'Eigenvalue constraint';
lmiinfo{11} = 'SOS constraint';
lmiinfo{15} = 'Uncertainty declaration';
lmiinfo{20} = 'Power cone constraint';
lmiinfo{21} = 'Exponential cone constraint';
lmiinfo{22} = 'Vectorized exponential cone constraints';
lmiinfo{54} = 'Vectorized second order cone constraints';
lmiinfo{58} = 'Vectorized power cone constraints';
lmiinfo{55} = 'Complementarity constraint';
lmiinfo{56} = 'Logic constraint';
header = {'ID','Constraint','Primal residual','Dual residual','Tag'};

if nargout==0
    disp(' ');
end

% Checkset is very slow for multiple SOS
% The reason is that REPLACE has to be called
% for every SOS. Instead, precalc on one vector
p=[];
p_dim = [];
ParVar=[];
soscount=1;
for j = 1:nlmi
    if F.clauses{j}.type==11
        pi = F.clauses{j}.data;   
        [v,ParVari] = sosd(pi);
        if isempty(v)
            p=[p;0];
            p_dim = [p_dim size(pi,1)];
        else
            p=[p;reshape(pi,[],1)];
            p_dim = [p_dim size(pi,1)];
            ParVar=unique([ParVar(:);ParVari(:)]);
        end
    end
end
if ~isempty(ParVar)
    ParVar = recover(ParVar);
    pp = replace(p,ParVar,double(ParVar));
    top = 1;
    clear p
    for j = 1:length(p_dim)
        p{j} = reshape(pp(top:top+p_dim(j)^2-1),p_dim(j),p_dim(j));
        top = top + p_dim(j)^2;
    end
end 

for j = 1:nlmi
    constraint_type = F.clauses{j}.type;
    if constraint_type==7 || constraint_type==8
        % Like categorizeproblem, apply these declarations to the
        % underlying decision variables, independent of shape and scale.
        F0 = value(recover(getvariables(F.clauses{j}.data)));
    elseif constraint_type~=11 && constraint_type~=56
        F0 = double(F.clauses{j}.data);
    end
    if ~((constraint_type == 56) || (constraint_type==11)) && any(isnan(F0(:)))
        res(j,1) = NaN;
    else
        switch F.clauses{j}.type
        case {1,9}
            if isa(F0,'intval')
                res(j,1) = full(min(inf_(veigsym(F0))));
            else
                res(j,1) = full(min(real(eig(F0))));                
            end
        case 2
            if isa(F0,'intval')
                res(j,1) = full(min(min(inf_(F0))));
            else
                res(j,1) = full(min(min(F0)));
            end
        case 3
            res(j,1) = -full(max(max(abs(F0))));
        case 4
            res(j,1) = full(F0(1)-norm(F0(2:end)));
        case 5
            res(j,1) = rotatedConeResidual(F0);
        case 7
            res(j,1) = -full(max(abs(F0(:)-round(F0(:)))));
        case 8
            res(j,1) = -full(max(min(abs(F0(:)),abs(F0(:)-1))));
        case {20,21,22,58}
            res(j,1) = coneResidual(constraint_type,F0);
        case 54
            res(j,1) = inf;
            for k = 1:size(F0,2)
                res(j,1) = min(res(j,1),full(F0(1,k)-norm(F0(2:end,k))));
            end 
        case 11
                 
            [v,ParVar] = sosd(F.clauses{j}.data);
            if isempty(v)
                res(j,1)=nan;
            else
                h = p{soscount}-v'*v;
                res(j,1) = full(max(max(abs(getbase(h)))));
            end
            soscount=soscount+1;
            
            case 56
                 res(j,1) = logicSatisfaction(F.clauses{j}.data);
            
        otherwise
            res(j,1) = nan;
        end
    end
    
    % Get the internal index   
    LMIid = F.LMIid(j);
    dual  = yalmip('dual',LMIid);
    if isempty(dual) || any(isnan(dual(:)))
        resdual(j,1) = NaN;
    else
        switch F.clauses{j}.type
            case {1,9}
                resdual(j,1) = min(eig(dual));
            case 2
                resdual(j,1) = min(min(dual));
            case 3
                resdual(j,1) = 0;
            case 4
                resdual(j,1) = dual(1)-norm(dual(2:end));
            case 5
                resdual(j,1) = rotatedConeResidual(dual);
            case 7
                resdual(j,1) = nan;
            case {20,58}
                % Rescaling the axes maps the dual power cone to the
                % primal power cone with the same exponent.
                a = F0(end,:);
                x = dual(1,:)./a;
                y = dual(2,:)./(1-a);
                if any(x<0 | y<0)
                    resdual(j,1) = min([x y]);
                else
                    resdual(j,1) = min(x.^a.*y.^(1-a)-sqrt(sum(abs(dual(3:end,:)).^2,1)));
                end
            case {21,22}
                u = dual(1,:);
                v = dual(2,:);
                slack = dual(3,:);
                inside = u<0;
                slack(inside) = slack(inside)-scaledExponential(-u(inside),v(inside)./u(inside)-1);
                slack(u>0 | (u==0 & v<0)) = -inf;
                resdual(j,1) = min(slack);
            case 54
                resdual(j,1) = inf;
                for k = 1:size(dual,2)
                    resdual(j,1) = min(resdual(j,1),full(dual(1,k)-norm(dual(2:end,k))));
                end
            otherwise
                resdual(j,1) = nan;
        end
    end
    
    if nargout==0
        data{j,1} = ['#' num2str(j)];        
        data{j,2} = lmiinfo{F.clauses{j}.type};
        data{j,3} = res(j,1);
        data{j,4} = resdual(j,1);
        data{j,5} = F.clauses{j}.handle;
        
        
        if ~islinear(F.clauses{j}.data)
            if is(F.clauses{j}.data,'signomial')
                classification = 'signomial';
            elseif is(F.clauses{j}.data,'bilinear')
                classification = 'bilinear';
            elseif is(F.clauses{j}.data,'quadratic')
                classification = 'quadratic';
            else
                classification = 'polynomial';
            end
            data{j,2} = [data{j,2} ' (' classification ')'];
        end
end
end

if nargout>0
    pres = res;
    dres = resdual;
else
    keep = ones(1,5);
    
    if length([data{:,5}])==0
        keep(5) = 0;
    end
    
    header = {header{:,find(keep)}};
    temp = {data{:,find(keep)}};
    data = reshape(temp,length(temp)/nnz(keep),nnz(keep));

    post{1} = 'A primal-dual optimal solution would show non-negative residuals.';
    post{end+1} = 'In practice, many solvers converge to slightly infeasible';
    post{end+1} = 'solutions, which may cause some residuals to be negative.';
    post{end+1} = 'It is up to the user to judge the importance and impact of';
    post{end+1} = 'slightly negative residuals (i.e. infeasibilities)';
    post{end+1} = 'https://yalmip.github.io/command/check/';
    post{end+1} = 'https://yalmip.github.io/faq/solutionviolated/';
    yalmiptable('',header,data,[],post);
    disp(' ');
end

function slack = rotatedConeResidual(v)
v = full(v(:));
x = v(1);
y = v(2);
if imag(x)~=0 || imag(y)~=0
    slack = -inf;
    return
end
z = abs(v(3:end));
if all(isfinite(v))
    % Scale both terms by the same power of two. Forming 2*x first
    % can overflow even when x*y is small, and both squares can overflow
    % at a finite boundary point.
    [~,e] = log2(max([0;z]));
    product = 0;
    if x~=0 && y~=0
        [fx,ex] = log2(real(x));
        [fy,ey] = log2(real(y));
        if any(z)
            e = max(e,ceil((ex+ey)/2));
        else
            e = ceil((ex+ey)/2);
        end
        product = pow2(2*fx*fy,ex+ey-2*e);
    end
    scaled = product - sum(pow2(z,-e).^2);
    slack = pow2(scaled,2*e);
    if scaled<0 && slack==0
        % An unrepresentably small violation must still be negative.
        slack = -eps(0);
    end
else
    slack = 2*(x*y)-norm(z)^2;
end
% A positive product alone cannot distinguish the two sign branches.
if x<0 || y<0
    slack = min(slack,min(x,y));
end

function res = logicSatisfaction(clause)

res = nan;
if ~any(strcmp(clause{1},{'ismember','iff','implies'}))
    return
end
a = clause{2};
b = clause{3};
if strcmp(clause{1},'ismember')
    if ~isa(a,'sdpvar') || ~isa(b,'double')
        return
    end
    x = value(a);
    if isempty(b) || any(isnan(x(:))) || any(isnan(b(:)))
        return
    end
    % Match ismember_internal. Joint alternatives are columns, while
    % a list of allowed values gives each entry an independent choice.
    if size(b,1)==numel(x) && size(b,2)>1
        res = -min(sum(abs(bsxfun(@minus,x(:),b)),1));
    else
        res = -max(min(abs(bsxfun(@minus,x(:),b(:).')),[],2));
    end
    return
end

atruth = logicTruth(a,b);
btruth = logicTruth(b,a);
if any(isnan(atruth)) || any(isnan(btruth))
    return
end
switch clause{1}
    case 'implies'
        res = 2*all(btruth >= atruth)-1;
    case 'iff'
        res = 2*all(btruth == atruth)-1;
end

function truth = logicTruth(a,other)
truth = nan;
if isa(a,'sdpvar')
    x = value(a);
    if ~any(isnan(x(:)))
        truth = x(:)==1;
    end
elseif isa(a,'lmi') || isa(a,'constraint')
    % Preserve constant rows as in iff_internal and implies_internal.
    F = lmi(a,[],[],1);
    if ~isa(other,'sdpvar') || numel(other)==1
        % A scalar indicator, or another constraint, refers to the
        % conjunction of all clauses and all rows.
        r = check(F);
        if ~any(isnan(r))
            truth = all(r>=0);
        end
        return
    end
    % Vector indicators refer to individual rows. The model pairs
    % equality and inequality groups in column-major order.
    eq = is(F,'equality');
    lp = is(F,'elementwise');
    if ~all(eq | lp)
        return
    end
    truth = true(numel(other),1);
    for group = {eq,lp}
        rows = find(group{1});
        if ~isempty(rows)
            x = value(sdpvar(extsubsref(F,rows)));
            if any(isnan(x(:))) || (numel(x)~=1 && numel(x)~=numel(other))
                truth = nan;
                return
            end
            if eq(rows(1))
                truth = truth & (x(:)==0);
            else
                truth = truth & (x(:)>=0);
            end
        end
    end
end
