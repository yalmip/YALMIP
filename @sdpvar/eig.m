function varargout = eig(varargin)
%EIG Eigenvalues of a symmetric or Hermitian symbolic matrix.
% EIG(X,B) also accepts a constant Hermitian positive definite B.

switch class(varargin{1})

    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.

        x = varargin{1};
        if ~ishermitian(x,true)
            error('YALMIP:eig:NonHermitian','EIG requires a symmetric or Hermitian symbolic matrix.');
        end
        if nargin>1
            B = varargin{2};
            if nargin~=2 || ~isnumeric(B) || ~isequal(size(B),size(x)) || ...
                    ~ishermitian(B) || any(isnan(B(:))) || any(isinf(B(:)))
                error('YALMIP:eig:InvalidMetric','EIG(X,B) requires a constant Hermitian positive definite B of the same size as X.');
            end
            [R,flag] = chol(double(B));
            if flag
                error('YALMIP:eig:InvalidMetric','EIG(X,B) requires a positive definite B.');
            end
            % B = R'*R. The transformed problem remains Hermitian.
            x = R'\(x/R);
        end
        y = yalmip('definemulti','eig_yalmip_internal',x,[size(x,1) 1]);
        varargout{1} = y;

    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
                     
        operator = CreateBasicOperator('callback');

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

        % Inofficial way to model several nonlinear variables in
        % one call
        varargout{2}.models = getvariables(t):getvariables(t)+length(X)-1;

    otherwise
        if nargin>1 && isa(varargin{2},'sdpvar')
            error('YALMIP:eig:InvalidMetric','EIG(X,B) requires a constant Hermitian positive definite B.');
        end
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
