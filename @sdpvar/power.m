function y = power(x,d)
%POWER (overloaded)

if (~isa(x,'sdpvar') && ndims(x)>2) || (~isa(d,'sdpvar') && ndims(d)>2)
    [x,d,dim] = expandNDElements(x,d);
    y = reshape(x .^ d,dim);
    return
end

% Vectorize x if d is vector
if numel(x)==1 & (numel(d)>1)
    x = x.*ones(size(d));
end
% Vectorize if x is a vector
if numel(d)==1 & (numel(x)>1)
    d = d.*ones(size(x));
end
if ~isequal(size(d),size(x))
    error('Dimension mismatch in power');
end

% Reuse code
if numel(x)==1 && numel(d)==1
    y = mpower(x,d);
    return 
end

if isa(d,'sdpvar')
    % Call helper which vectorizes the elements
    y = powerinternalhelper(d,x);
    if isa(y,'sdpvar')
        y.extra.createTime = definecreationtime;
    end
    return
end

% Sanity Check
if prod(size(d))>1
    if any(size(d)~=size(x))
        error('Matrix dimensions must agree.');
    end
else
    d = ones(x.dim(1),x.dim(2))*d;
end

% Trivial cases
if isnumeric(d)
    if all(all(d==0))
        y = ones(x.dim(1),x.dim(2));
        return
    end
    if all(all(d==1))
        y = x;
        return
    end
    if isnan(d)
        disp('You have NaNs in model (<a href="yalmip.github.io/naninmodel">learn to debug</a>)')
        error('NaN power makes no sense.');
    end
end

% With a common exponent, raise each distinct unit monomial once. Reuse
% can place the variables in a different order than the entries of x.
different = ~all(d(:)==d(1));
if ~different && nnz(x.basis)==numel(x) && ~nnz(x.basis(:,1))
    [rows,cols,values] = find(x.basis);
    if all(values==1)
        order = zeros(numel(x),1);
        order(rows) = cols-1;
        if all(order)
            ids = monomialPowerIndices(x.lmi_variables,d(1));
            y = reshape(recover(ids(order)),x.dim);
            y.extra.createTime = definecreationtime;
            return
        end
    end
end

% Fractional, negative or different powers of general expressions.
fractional = any(any((ceil(d)-d>0)));
negative = any(any(d<0));
if fractional | negative | different
    if x.dim(1)>1 | x.dim(2)>1
        [n,m] = size(x);        
        y = [];
        for i = 1:n % FIX : Vectorize!
            if m == 1
                temp = extsubsref(x,i,1).^d(i,1);
            else
                temp = [];
                for j = 1:m
                    temp = [temp extsubsref(x,i,j).^d(i,j)];
                end
            end
            y = [y;temp];
        end
        if isa(y,'sdpvar')
            y.extra.createTime = definecreationtime;
        end
        return
    else
        base = getbase(x);
        if isequal(base,[0 1])
            mt = yalmip('monomtable');
            var = getvariables(x);
            previous_var = find((mt(:,var)==d)  & (sum(mt~=0,2)==1));
            if isempty(previous_var)
                mt(end+1,:) = mt(getvariables(x),:)*d;
                yalmip('setmonomtable',mt);
                y = recover(size(mt,1));
            else
                y = recover(previous_var);
            end
        elseif (size(base,2) == 2) & base(1)==0
            % Something like a*t^-d
            y = base(2)^d*recover(getvariables(x))^d;
        else
            error('Only unit scalars can have negative or non-integer powers.');
        end
    end
    y.extra.createTime = definecreationtime;
    return
end

% Back to scalar power...
d = d(1,1);
if x.dim(1)>1 | x.dim(2)>1
    switch d
        case 0
            y = 1;
        case 1
            y = x;
        otherwise
            y = x.*power(x,d-1);
    end
else
    error('This should not appen. Report bug (power does not use mpower)')
end
