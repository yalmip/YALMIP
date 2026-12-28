function varargout = geomean2(varargin)
%GEOMEAN2 Nonlinear operator in YALMIP
%
% t = GEOMEAN2(X)
%
% For Hermitian matrix X, returns det(X)^(1/(2^ceil(log2(length(X)))))
%
% For real vector X, returns prod(X)^(1/(2^ceil(log2(length(X)))))
%
% This concave function is monotonically growing in det(P)
% for P>0, so  it can be used for maximizing det(P), 
% or to add lower bound constraints on the determinant.
%
% When GEOMEAN2 is used in a problem, the domain constraint
% X>=0 is automatically added to the problem.
%
% Note that the function is the geometric mean of
% the elements (or eigenvalues) if the dimension of 
% X is a power of 2, hence the name GEOMEAN2.
%
% See also SDPVAR, SDPVAR/GEOMEAN, SUMK, SUMABSK

switch class(varargin{1})
    
case 'double' % What is the numerical value of this argument (needed for displays etc)        
    X = varargin{1};
    [n,m] = size(X);
    % The graph appends ones up to the next power of two. These add
    % nothing to the log product but do count towards the root.
    k = 2^nextpow2(length(X));
    if isscalar(X)
        varargout{1} = X;
    elseif min(n,m)==1
        if isreal(X) && all(X>=0)
            if any(X==0)
                varargout{1} = 0;
            else
                X = full(X);
                y = exp(sum(log(X))/k);
                varargout{1} = min(max(y,min(1,min(X))),max(1,max(X)));
            end
        else
            varargout{1} = prod(X)^(1/k);
        end
    elseif n==m && norm(X-X',1)<n*eps
        [R,p] = chol(X);
        if p==0
            y = exp(2*sum(log(full(diag(R))))/k);
            varargout{1} = min(y,max(1,full(max(real(diag(X))))));
        else
            % A singular matrix may have no zero columns. Check the
            % pivots before multiplying them, since Inf*0 would be NaN.
            if issparse(X)
                [~,U,~,~] = lu(X);
            else
                [~,U] = lu(X);
            end
            if any(diag(U)==0)
                varargout{1} = 0;
            else
                % Retain the previous convention outside the PSD domain.
                varargout{1} = real(det(X))^(1/k);
            end
        end
    else
        error('GEOMEAN2 can only be applied to real vectors and Hermitian matrices');
    end
    
case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
    X = varargin{1};
    [n,m] = size(X);
    if is(varargin{1},'hermitian') | min(n,m)==1
        varargout{1} = yalmip('define',mfilename,varargin{:});    
    else
        error('GEOMEAN2 can only be applied to real vectors and Hermitian matrices');
    end
    
case 'char' % YALMIP send 'model' when it wants the epigraph or hypograph
    if isequal(varargin{1},'graph')
        t = varargin{2}; % Second arg is the extended operator variable
        X = varargin{3}; % Third arg and above are the args user used when defining t.           
        varargout{1} = detset(t,X,1);
        if issymmetric(X)
            varargout{2} = struct('convexity','concave','monotonicity','none','definiteness','positive','model','graph');
        else
            varargout{2} = struct('convexity','concave','monotonicity','increasing','definiteness','positive','model','graph');
        end
        varargout{3} = X;
    else           
    end    
otherwise
end
