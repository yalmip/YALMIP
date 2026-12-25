function [model,changed] = convert_polynomial_to_quadratic(model)

% Assume we don't do anything
changed = 0;

% Are there really any non-quadratic terms?
already_done = 0;
model.bilinearizations = [];
while any(model.variabletype > 2)% & any(model.variabletype >= 3 & (sum(model.monomtable|model.monomtable,2)==2)')
    % Bugger...
    changed = 1;
    
    model = update_monomial_bounds(model,(already_done+1):size(model.monomtable,1));
    already_done = size(model.monomtable,1);

    % We start with x^n*x^m terms
    polynomials = find(model.variabletype >= 3 & (sum(model.monomtable|model.monomtable,2)==2)');
    found = 0;
    for q = 1:length(polynomials)
        s = model.monomtable(polynomials(q),:);
        if diff(nonzeros(s))==0
            polynomials = polynomials(q);
            found = 1;
            break
        end
    end  
    if ~found
        % Find a higher order term then
        polynomials = find(model.variabletype >= 3);  
    end
    
    % Start with the highest order monomial (the bilinearization is not
    % unique, but by starting here, we get a reasonable small
    % bilineared model
    [i,j] = max(sum(abs(model.monomtable(polynomials,:)),2));
    polynomials = polynomials(j);

    powers = model.monomtable(polynomials,:);
    if any(powers < 0)
        model = eliminate_signomial(model,polynomials,powers);
    elseif nnz(powers) == 1
        model = bilinearize_recursive(model,polynomials,powers);
    else
        model = bilinearize_recursive(model,polynomials,powers);
    end
end
if ~isempty(model.bilinearizations)
    model.bilinearizations = unique(model.bilinearizations,'rows');    
    n = length(model.c);
    m = size(model.bilinearizations,1);
    % w <= x    
    Q1 = sparse(1:m,1 + model.bilinearizations(:,1),-1,m,n+1)+sparse(1:m,1 + model.bilinearizations(:,2),1,m,n+1);
    % w <= y    
    Q2 = sparse(1:m,1 + model.bilinearizations(:,1),-1,m,n+1)+sparse(1:m,1 + model.bilinearizations(:,3),1,m,n+1);
    % w >= x + y -1 
    Q3 = sparse(1:m,1 + model.bilinearizations(:,1),1,m,n+1)+sparse(1:m,1 + model.bilinearizations(:,2),-1,m,n+1) + sparse(1:m,1 + model.bilinearizations(:,3),-1,m,n+1) +  sparse(1:m,1 ,1,m,n+1);
    % Keep the cone blocks after all scalar inequalities.
    lastLinear = model.K.f + model.K.l;
    model.F_struc = [model.F_struc(1:lastLinear,:);Q1;Q2;Q3;model.F_struc(lastLinear+1:end,:)];
    model.K.l = model.K.l + 3*m;
end

function   model = eliminate_signomial(model,polynomial,powers);
% Silly bug
if isempty(model.F_struc)
    model.F_struc = zeros(0,length(model.c) + 1);
end

% x^(-p1)*w^(p2)
powers_pos = powers;
powers_neg = powers;
powers_pos(powers_pos<0) = 0;
powers_neg(powers_neg>0) = 0;
[model,index_neg] = findoraddlinearmonomial(model,-powers_neg); 
if any(powers_pos)
    [model,index_pos] = findoraddlinearmonomial(model,powers_pos);
else
    index_pos = [];
end
% Now create a new variable y, used to model x^(-p1)*w^(p2)
% We will also add the constraint y*x^p1 = w^p2
model.monomtable(polynomial,:) = 0;
model.monomtable(polynomial,polynomial) = 1;
model.variabletype(polynomial) = 0;
model.high_monom_model = blockthem(model.high_monom_model,[polynomial powers_neg]);;

if ~isempty(model.x0);
    model.x0(polynomial) = prod(model.x0(find(powers_neg))'.^powers_neg);
end
powers = -powers_neg;
powers(polynomial) = 1;
[model,index_xy] = findoraddmonomial(model,powers);
model.lb(index_xy) = 1;
model.ub(index_xy) = 1;

model = convert_polynomial_to_quadratic(model);

function   model = bilinearize_recursive(model,polynomial,powers);
% Silly bug
if isempty(model.F_struc)
    model.F_struc = zeros(1,length(model.c) + 1);
    model.K.l = 1;
end
% variable^power
if nnz(powers) == 1
    univariate = 1;
    variable = find(powers);
    p1 = floor(powers(variable)/2);
    p2 = ceil(powers(variable)/2);
    powers_1 = powers;powers_1(variable) = p1;
    powers_2 = powers;powers_2(variable) = p2;
else
    univariate = 0;
    variables = find(powers);
    mid = floor(length(variables)/2);
    variables_1 = variables(1:mid);
    variables_2 = variables(mid+1:end);
    powers_1 = powers;
    powers_2 = powers;
    powers_1(variables_2) = 0;
    powers_2(variables_1) = 0;
end
if nnz(powers_1)==1 && nnz(powers_2)==1 && nonzeros(powers_1) == nonzeros(powers_2)
    % We have x^n*y^n. Instead of writing as (x^n)*(y^n)=u*v,u==x^n,v==y^n we intrduce
    % (x*y)^n = u^n, u == x*y
    n = nonzeros(powers_1);
    powers_1_ = powers_1/n + powers_2/n;
    [model,index1] = findoraddlinearmonomial(model,powers_1_);
    model.monomtable(polynomial,:) = 0;
    model.monomtable(polynomial,index1) = n;
    if even(n) && model.ub(polynomial) >= 0
        invbound = monomialRootBound(model.ub(polynomial),n,true);
        model.lb(index1) = max(model.lb(index1),-invbound);
        model.ub(index1) = min(model.ub(index1),invbound);
    end    
    if n > 2
        model.variabletype(polynomial) = 3;
    elseif n == 2
        model.variabletype(polynomial) = 2;
    else 
        model.variabletype(polynomial) = 1;
    end
else
    [model,index1] = findoraddlinearmonomial(model,powers_1);
    [model,index2] = findoraddlinearmonomial(model,powers_2);
    model.monomtable(polynomial,:) = 0;
    model.monomtable(polynomial,index1) = model.monomtable(polynomial,index1) + 1;
    model.monomtable(polynomial,index2) = model.monomtable(polynomial,index2) + 1;
    if index1 == index2
        model.variabletype(polynomial) = 2;
    else
        model.variabletype(polynomial) = 1;
    end
end


function [model,index] = findoraddmonomial(model,powers)

if length(powers) < size(model.monomtable,2)
    powers(size(model.monomtable,1)) = 0;
end

index = findrows(model.monomtable,powers);

if isempty(index)
    model.monomtable = [model.monomtable;powers];
    model.monomtable(end,end+1) = 0;
    index = size(model.monomtable,1);
    model.c(end+1) = 0;
    model.Q(end+1,end+1) = 0;
    if size(model.F_struc,1)>0
        model.F_struc(1,end+1) = 0;
    else
        model.F_struc = zeros(0, size(model.F_struc,2)+1);
    end
    bound = powerbound(model.lb,model.ub,powers);
    model.lb(end+1) = bound(1);
    model.ub(end+1) = bound(2);
    if ~isempty(model.x0)
        model.x0(end+1) = 0;
    end
    switch sum(powers)
        case 1
            model.variabletype(end+1) = 0;
        case 2
            if nnz(powers)==1
                model.variabletype(end+1) = 2;
            else
                model.variabletype(end+1) = 1;
            end
        otherwise
            model.variabletype(end+1) = 3;
    end
end

function [model,index] = findoraddlinearmonomial(model,powers);

% Classify the actual product being lifted. For example, (b*x)^2 uses
% one continuous auxiliary even when one of the two factors is binary.
factors = find(powers);
isBinary = all(ismember(factors,model.binary_variables));
if isBinary
    % Positive powers of a binary variable are the variable itself.
    powers(factors) = 1;
end
if sum(powers) == 1
    if length(powers)<size(model.monomtable,2)
        powers(size(model.monomtable,2)) = 0;
    end
    hash = (1:size(model.monomtable,2))';
    Zhash = model.monomtable*hash;
    powerhash = powers*hash;
    index = find(Zhash == powerhash & model.variabletype(:) == 0);
    if length(index)>1    
        index = findrows(model.monomtable,powers);
    end
    return
end

% We want to see if the monomial x^powers already is modelled by a linear
% variable. If not, we create the linear variable and add the associated
% constraint y == x^powers
index = [];
if ~isempty(model.high_monom_model)
    if length(powers)>size(model.high_monom_model,2)+1
        model.high_monom_model(1,end+1) = 0;
    end
     Z = model.high_monom_model(:,2:end);
     if size(Z,2) < length(powers)
         Z(1,length(powers)) = 0;
     end
     %hash = (1:size(Z,2))';
     hash = 1 + ceil(10000*rand(1,length(powers)))';
     Zhash = Z*hash;
     powerhash = powers*hash;
     q = find(Zhash == powerhash);
     if ~isempty(q)
         if length(q)==1 && isequal(Z(q,:),powers)
            index = q;
            index = model.high_monom_model(index,1);
            return
         elseif length(q)>1             
            index = q(findrows(Z(q,:),powers));
            if ~isempty(index)
                index = model.high_monom_model(index,1);
                return
            end
         end
     end
  %  end
end
% OK, we could not find a linear model of this monomial. We thus create a
% linear variable, and add the constraint. Note that it is assumed that the
% nonlinear monomial x^power does exist
[model,index_nonlinear] = findoraddmonomial(model,powers);
model.monomtable(end+1,end+1) = 1;
model.variabletype(end+1) = 0;
index = length(model.c)+1;
if isBinary
    model.binary_variables(end+1) = index;
end
if isBinary && length(factors) == 2
    model.bilinearizations(end+1,:) = [index factors];
    model.F_struc(1,end+1) = 0;
else
    % Only the two-binary linearization above replaces this equality.
    model.F_struc = [zeros(1,size(model.F_struc,2));model.F_struc];
    model.K.f = model.K.f + 1;
    model.F_struc(1,end+1) = 1;
    model.F_struc(1,1+index_nonlinear) = -1;
end
model.c(end+1) = 0;
model.Q(end+1,end+1) = 0;
model.high_monom_model = blockthem(model.high_monom_model,[length(model.c) powers]);;
if ~isempty(model.x0);
    model.x0(end+1) = model.x0(index_nonlinear);
end
model.lb(end+1) = model.lb(index_nonlinear);
model.ub(end+1) = model.ub(index_nonlinear);

function z = initial(x0,powers)
z = 1;
vars  = find(powers);
for k = 1:length(vars)
    z = z * x0(vars(k))^powers(vars(k));
end

function A = blockthem(A,B)
n = size(A,2);
m = size(B,2);
A = [A zeros(size(A,1),max([0 m-n]));B zeros(size(B,1),max([0 n-m]))];
