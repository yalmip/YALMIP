function varargout = iff_internal(varargin)
X = varargin{1};
Y = varargin{2};

if nargin == 2
    zero_tolerance = 1e-5;
else
    zero_tolerance = abs(varargin{3});
end

% Normalize data
if isa(Y,'constraint')
    Y=lmi(Y,[],[],1);
end
if isa(X,'constraint')
    X=lmi(X,[],[],1);
end
if isa(X,'lmi') & isa(Y,'sdpvar')
    temp = X;
    X = Y;
    Y = temp;
end

[X,FX] = normalizeLogicOperand(X);
[Y,FY] = normalizeLogicOperand(Y);
if isa(X,'sdpvar') & isa(Y,'sdpvar')
    % user presumably works with binary variables
    varargout{1} = [Y == X];
    
elseif (isa(X,'sdpvar') & isa(Y,'lmi'))
    % Binary variable iff a constraint holds
    switch settype(Y)
        case 'elementwise'  % binary X <--> Y(:)>=0
            varargout{1} = binary_iff_lp(X,normalizeDiscreteRows(-sdpvar(Y)),zero_tolerance);
        case 'equality'
            varargout{1} = binary_iff_equality(X,normalizeDiscreteRows(sdpvar(Y)),zero_tolerance);
        case 'multiple'
            Y1 = Y(find(is(Y,'equality')));
            Y2 = Y(find(is(Y,'elementwise')));
            if length(Y1)+length(Y2)~=length(Y)
                error('YALMIP:iff:UnsupportedConstraint', ...
                    'IFF supports only linear equalities and inequalities in a constraint list.');
            end
            % Glue using intermediate variables holding truth of each set
            % of constraints. X is true iff both di are true and v.v.
            % Hence, we make a recursive call with two new models
            binvar d1 d2
            C1 = iff_internal(d1,Y1,zero_tolerance);
            C2 = iff_internal(d2,Y2,zero_tolerance);
            C3 = [X <= d1,X <= d2,X >= d1+d2-1];
            varargout{1} = [C1, C2, C3];
          %  varargout{1} = [iff_internal(X,Y1),iff_internal(X,Y2)];
        otherwise
            error('IFF not implemented for this case');
    end    
elseif isa(X,'lmi') & isa(Y,'lmi')
    % Constraint holds iff constraint holds. 
    % Glue using an intermediate variable
    binvar d    
    C1 =  iff_internal(d,X,zero_tolerance);
    C2 =  iff_internal(d,Y,zero_tolerance);
    varargout{1} = [C1,C2];
end
if ~isempty(FX) || ~isempty(FY)
    varargout{1} = [FX,FY,varargout{1}];
end

function F = binary_iff_lp(X,f,zero_tolerance)
% X == 1    <=>   f<=0
[M,m,infbound] = derivebounds(f);
if infbound
    warning('You have unbounded variables in IFF leading to a lousy big-M relaxation.');
end

[nf,mf]=size(f);
if nf*mf==1    
    F = linearnegativeconstraint_iff_binary(f,X,M,m,zero_tolerance);
else
    f = reshape(f,nf*mf,1);
    di = binvar(nf*mf,1);
    F = linearnegativeconstraint_iff_binary(f,di,M,m,zero_tolerance);
    if length(X)==1
        % X is true iff all rows hold
        F = [F, X>=sum(di)-length(di)+1, X <= di];
    else
        % This must be a vectorized X(i) iff f(i)
        F = [F, di == X(:)];
    end
    
    % Opposing bounds with a nonempty interval cannot both be violated.
    partner = oppositeBounds(getbase(f));
    rows = find(partner);
    if ~isempty(rows)
        F = F + (di(rows)+di(partner(rows)) >= 1);
    end
end

function partner = oppositeBounds(B)

n = size(B,1);
b = full(B(:,1));
A = B(:,2:end);
% Projections only select candidates. Check the actual coefficients too.
keys = A*gen_rand_hash(0,size(A,2),1);
[~,group] = groupRowsByKey([A;-A],[keys;-keys]);
partner = zeros(n,1);
% Keep the cut only for a unique later row j with A(j,:) = -A(i,:)
% and b(j) <= -b(i). The two smallest offsets suffice, even for ties.
best = zeros(max(group),1);
second = inf(size(best));
for i = n:-1:1
    g = group(n+i);
    j = best(g);
    if j && b(j)<=-b(i) && second(g)>-b(i)
        partner(i) = j;
    end
    g = group(i);
    j = best(g);
    if ~j
        best(g) = i;
    elseif b(i)<b(j)
        second(g) = b(j);
        best(g) = i;
    else
        second(g) = min(second(g),b(i));
    end
end

function F = binary_iff_equality(X,Y,zero_tolerance)

Y = Y(:);
if numel(Y)==1
    [truth,F] = binaryEqualityIndicator(Y);
    if ~isempty(truth)
        F = [F,combineTruth(X,truth)];
        return
    end
end
% For a row b+a*y with binary y, the two possible values are b
% and b+a. Handle both orientations of y==0 and y==1.
if all(ismember(getvariables(Y),yalmip('binvariables')))
    B = getbase(Y);
    A = B(:,2:end);
    b = B(:,1);
    a = sum(A,2);
    if all(sum(A~=0,2)==1 & abs(a)==1 & (b==0 | b==-a))
        truth = 1-(a+2*b).*Y;
        F = combineTruth(X,truth);
        return
    end
end
d = binvar(length(Y),3,'full');
% We have to model every single line of equality.
% di1 : Yi < -eps
% di2 : -eps < Yi < eps
% di3 : eps < Yi
C = sum(d,2)==1;
[M,m,infbounds] = derivebounds(Y);
for i = 1:length(Y)
    if isIntegerAffineArgument(Y(i),true)
        eps = 0.5;
    else
        eps = 0;
    end
    C1 =  binary_iff_lp(d(i,1),Y(i)+eps,abs(zero_tolerance));             % Y <-eps
    C2 =  binary_iff_lp(d(i,2),[Y(i)-eps;-eps-Y(i)],abs(zero_tolerance)); % -eps < Y < eps
    C3 =  binary_iff_lp(d(i,3),eps-Y(i),abs(zero_tolerance));             % eps < Y 
    C = [C, C1,C2,C3];
    % Cut off some trivial cases
    if m(i)>=0
        C = [C,d(i,1)==0];
    elseif M(i)<=0
        C = [C,d(i,3)==0];
    end
end
F = [C,combineTruth(X,d(:,2))];

function F = combineTruth(X,truth)
% A scalar indicator is true iff every equality holds. A vector
% supplies one indicator per row, as in binary_iff_lp.
if numel(X)==1 && numel(truth)>1
    F = [X<=truth, X>=sum(truth)-numel(truth)+1];
else
    F = (X(:)==truth);
end
