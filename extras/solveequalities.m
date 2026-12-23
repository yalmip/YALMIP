function [x_equ,H,A_equ,b_equ,factors] = solveequalities(F_struc,K,unitary)
%SOLVEEQUALITIES Express the solutions of A*x=b as x_equ+H*z.
if nargin<3
    unitary = 1;
end
factors = [];

% Projected values can coincide for distinct equations. Keep the original
% coefficients for the caller's consistency check.
equations = F_struc(1:K.f,:);
if K.f>1
    keys = equations*(1+rand(size(equations,2),1));
    remove = findDuplicateRows(equations,keys,1,K.f);
    equations(remove,:) = [];
end
A_equ = equations(:,2:end);
b_equ = -equations(:,1);
[m,n] = size(A_equ);

% Equilibrate the equations before testing rank. A whole row or a whole
% variable may be expressed in much smaller units than the others.
rowScale = full(max(abs(A_equ),[],2));
rowScale(rowScale==0) = 1;
A = spdiags(1./rowScale,0,m,m)*A_equ;
b = b_equ./rowScale;
colScale = full(max(abs(A),[],1))';
colScale(colScale==0) = 1;
illScaled = any(colScale<sqrt(eps));
if (~unitary || illScaled) && m<=n
    [x_equ,H] = basicSolution(A,b,colScale,unitary);
    if ~isempty(x_equ)
        return
    end
end

% In a rank-deficient system, use column scaling for pivot selection
% only. Undoing a large scaling on the solution can amplify roundoff or
% move the origin so far that distinct bounds round to the same value.
if illScaled
    D = spdiags(1./colScale,0,n,n);
    [~,R,order] = qr(full(D*A'),0);
    r = numericalRank(R);
    independent = order(1:r);
    if r>0
        [x_equ,H] = basicSolution(A(independent,:),b(independent),colScale,unitary);
        if ~isempty(x_equ)
            return
        end
    end
end

try
    [Q,R,E] = qr(full(A)');
catch
    [Q,R,E] = qr(A');
end
r = numericalRank(R);
rhs = E'*b;
x_equ = Q(:,1:r)*(R(1:r,1:r)'\rhs(1:r));
H = Q(:,r+1:end);

function r = numericalRank(R)
k = min(size(R));
r = nnz(abs(diag(R(1:k,1:k)))>max(size(R))*eps(norm(R,inf)));

function [x,H] = basicSolution(A,b,colScale,unitary)
% Prefer the largest available pivots in the original coordinates and
% check each pivot in the units of its own variable. A = U'*L'*P.
[m,n] = size(A);
[L,U,P] = lu(A');
scale = P*colScale;
scale = scale(1:m);
U = spdiags(1./scale,0,m,m)*U;
if any(abs(diag(U))<=max(m,n)*eps(norm(U,inf)))
    x = [];
    H = [];
    return
end
T = L(1:m,:)';
x = P'*[T\((U'\b)./scale);sparse(n-m,1)];
B = T\L(m+1:end,:)';
if unitary && m<n
    % Factor the m pivot equations, not the potentially much wider
    % matrix of n-m null vectors.
    [Q,~] = qr(full([speye(m);B']));
    H = P'*Q(:,m+1:end);
else
    H = P'*[-B;speye(n-m)];
end
