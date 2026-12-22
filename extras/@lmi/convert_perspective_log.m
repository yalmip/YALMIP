function [F,h] = convert_perspective_log(F,h,options)
% Recognize exact perspective products after the model supplies signs.
% Replacing only the product leaves other uses of the log or ratio intact.
[mt,type] = yalmip('monomtable');
if ~any(type==4) || ~any(type==1)
    return
end
% Reject unrelated models before unpacking the global operator list.
products = find(type==1);
if ~nnz(mt(products,yalmip('extvariables')))
    return
end
ext = yalmip('extstruct');
ext = ext(strcmp({ext.fcn},'log') | strcmp({ext.fcn},'exp'));
if isempty(ext)
    return
end
% The global monomial table can contain earlier, unrelated models. Only
% inspect operator arguments that actually occur in a bilinear product.
[rows,cols] = find(mt(products,[ext.computes]));
if isempty(rows)
    return
end
used = false(1,numel(type));
used(getvariables(F)) = true;
used(getvariables(h)) = true;
LU = [];
old = [];
new = {};
% Nested operator arguments may be shared across models. Leave them
% untouched and substitute only direct terms in the objective and rows.
for j = find(used(products(rows)))
    k = products(rows(j));
    i = cols(j);
    arg = ext(i).arg{1};
    if ~isa(arg,'sdpvar') || ~isequal(getbase(arg),[0 1])
        continue
    end
    input = getvariables(arg);
    if type(input)~=4
        continue
    end
    if mt(k,ext(i).computes)~=1 || nnz(mt(k,:))~=2
        continue
    end
    [~,factors,powers] = find(mt(input,:));
    if numel(factors)~=2 || ~any(powers==1) || ~any(powers==-1)
        continue
    end
    numerator = factors(powers==1);
    denominator = factors(powers==-1);
    islog = strcmp(ext(i).fcn,'log');
    if mt(k,denominator)==1
        scale = denominator;
        other = numerator;
        multiplier = 1;
    elseif islog && mt(k,numerator)==1
        scale = numerator;
        other = denominator;
        multiplier = -1;
    else
        continue
    end
    if isempty(LU)
        % Do not reuse bounds from a previous optimize call.
        avoidEqualities = [];
        if isfield(options,'avoidequalitybounds')
            avoidEqualities = true;
        end
        LU = getbounds(F,avoidEqualities,repmat([-inf inf],numel(type),1));
    end
    % Raw division and log are undefined at zero. Use explicit plog or
    % pexp for the closed extension at a zero scale.
    if ~(LU(scale,1)>0 && (~islog || LU(other,1)>0))
        continue
    end
    x = recover([scale other]);
    if islog
        term = multiplier*plog(x);
    else
        term = pexp(x);
    end
    old(end+1) = k;
    new{end+1} = term;
end
if isempty(old)
    return
end
delta = vertcat(new{:})-recover(old);
h = substitute(h,old,delta);
F = flatten(F);
for i = 1:length(F.clauses)
    F.clauses{i}.data = substitute(F.clauses{i}.data,old,delta);
end

function y = substitute(y,old,delta)
if isa(y,'sdpvar')
    [present,pos] = ismember(old,getvariables(y));
    if any(present)
        B = getbase(y);
        y = y + reshape(B(:,1+pos(present))*delta(present),size(y));
    end
end
