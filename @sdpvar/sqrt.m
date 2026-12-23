function varargout = sqrt(varargin)
%SQRT (overloaded)
%
% t = sqrt(x)
%
% The variable t can only be used in concavity preserving
% operations such as t>=1, max t etc.
%
% When SQRT is used in a problem, the domain constraint
% (x>=0) is automatically added to the problem.
%
% In nonconvex cases, use sqrtm instead.
%
% See also CPOWER

switch class(varargin{1})
    
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        X = varargin{1};
        [n,m] = size(X);
        if is(varargin{1},'real') %& (n*m==1)
            varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        else
            error('SQRT can only be applied to real scalars');
        end
        
        
    case 'char' % YALMIP send 'model' when it wants the epigraph or hypograph
        switch varargin{1}
            case 'graph'
                
                t = varargin{2}; % Second arg is the extended operator variable
                X = varargin{3}; % Third arg and above are the args user used when defining t.
                if is(X,'linear')
                    varargout{1} = (cone([(X-1)/2;t],(X+1)/2));
                    varargout{2} = struct('convexity','concave','monotonicity','increasing','definiteness','positive');
                    varargout{3} = X;
                elseif is(X,'quadratic')
                    [F,x] = check_for_special_cases(X,t);
                    if isempty(F)
                        varargout{1} = [];
                        varargout{2} = [];
                        varargout{3} = [];
                    else
                        varargout{1} = F;
                        varargout{2} = struct('convexity','convex','monotonicity','none','definiteness','positive');
                        varargout{3} = x;
                    end
                    
                else
                    varargout{1} = [];
                    varargout{2} = [];
                    varargout{3} = [];
                end
                
            otherwise
                varargout{1} = [];
                varargout{2} = [];
                varargout{3} = [];
        end
    otherwise
end


function [F,x] = check_for_special_cases(q,t)
% Check if user is constructing sqrt(quadratic). If that is the case,
% return norm(linear)
F = [];
x = [];
if length(q)>1
    return
end
[Q,c,f,x,info] = quaddecomp(q);
if info~=0 || ~nnz(Q) || f<0 || (f==0 && nnz(c)>0)
    return
end
% A zero diagonal of a positive semidefinite Gram matrix requires its
% whole row to vanish. Every variable here occurs in Q or c.
diagonal = full(diag(Q));
if any(diagonal<=0) || ~all(isfinite(nonzeros(Q))) || ...
        ~all(isfinite(nonzeros(c))) || ~isfinite(f)
    return
end
scale = sqrt(diagonal);

% Seek q = ||R*x+d||^2 + remainder. Keep sparse Cholesky for the
% positive definite case, including shifted sums of squares.
[R,p] = chol(Q);
if p || any(diag(R) <= sqrt(eps)*scale)
    % A singular Gram matrix is valid. Normalize the diagonal before
    % testing curvature so a large variable cannot mask a negative mode
    % in another block. Singular values alone would erase the sign.
    n = length(diagonal);
    D = spdiags(1./scale,0,n,n);
    A = D*Q*D;
    if norm(A(:),inf)>1+16*eps
        return
    end
    A = full((A+A')/2);
    [V,S] = eig(A);
    e = diag(S);
    tol = 16*eps(max(abs(e)));
    if any(e < -tol)
        return
    end
    keep = e>tol;
    % Factor an independent principal block. Solving for the remaining
    % columns from A preserves zeros between unrelated blocks, even when
    % repeated eigenvalues allow the eigenvectors to mix those blocks.
    [~,~,order] = qr(bsxfun(@times,sqrt(e(keep)),V(:,keep)'),'vector');
    cols = order(1:nnz(keep));
    [U,p] = chol(A(cols,cols));
    if p
        return
    end
    R = U'\A(cols,:);
    R(:,cols) = U;
    d = U'\(c(cols)./(2*scale(cols)));
    % In exact arithmetic R'*d = diag(scale)*A(:,cols)*(U\d).
    % Use that product to account for roundoff in the dependent columns
    % without letting a shift in a separate block mask a missing term.
    linearScale = scale.*(abs(A(:,cols))*abs(U\d));
    R = R*spdiags(scale,0,n,n);
else
    if nnz(c)
        % Scale the triangular system when the variables have very
        % different units.
        n = length(diagonal);
        U = R*spdiags(1./scale,0,n,n);
        d = U'\(c./(2*scale));
    else
        d = sparse(size(R,1),1);
    end
    linearScale = abs(R')*abs(d);
end

% For rank deficient Q, a shift need not exist. Check the linear
% coefficient identity in every coordinate, including dependent ones.
tol = 16*size(R,1)*eps;
residual = 2*(R'*d)-c;
if any(~isfinite(residual)) || any(abs(residual) > tol*(2*linearScale+abs(c)))
    return
end
shift = d'*d;
remainder = f-shift;
if ~isfinite(shift) || remainder < -tol*max(f,shift)
    return
end
F = cone([R*x+d;sqrt(max(0,remainder))],t);
