function varargout = huber(varargin)
% HUBER  Returns the Hüber function (convex operator)
%
% p = HUBER(x,M)
%
% Returns sum_i h(x_i,M) where h(x) is the scalar Hüber function
%  h(x) = x^2         if |x|<=M
%         M(2*|x|-M)  otherwise
%
% The Hüber functions is convex and non-monotonic.

switch class(varargin{1})

    case 'double'

        [x,M] = inputs(varargin{:});
        y = x.^2;
        r = find(abs(x) > M);
        y(r) = M(r).*(2*abs(x(r)) - M(r));
        varargout{1} = sum(y);
        
    case 'sdpvar' % Pass on args and save them.

        [X,M] = inputs(varargin{:});
        y = [];
        for i = 1:size(X,2)
            varargin{1} = X(:,i);
            varargin{2} = M(:,i);
            y = [y yalmip('define',mfilename,varargin{:})];
        end
        varargout{1} = y;

    case 'char' % YALMIP send 'model' when it wants the epigraph or hypograph
        if isequal(varargin{1},'graph')
            t = varargin{2};
            X = varargin{3};
            M = varargin{4};

            u = sdpvar(length(X),1);
            v = sdpvar(length(X),1);

            % From Mangasarian & Musicant
            E = [-v <= X-u <= v, (u'*u + 2*sum(M.*v) <= t):'placeholder'];
            replacer.this = t;
            replacer.with = u'*u + 2*sum(M.*v);
            varargout{1} = E;
            varargout{2} = struct('convexity','convex','monotonicity','none','definiteness','positive','model','graph','replace',replacer);
            varargout{3} = X;

        else
            varargout{1} = [];
            varargout{2} = [];
            varargout{3} = [];
        end
    otherwise
end

function [x,M] = inputs(x,M)
if nargin<2
    M = 1;
end
if ~isnumeric(M) || ~isreal(M) || any(~isfinite(M(:)) | M(:)<0)
    error('YALMIP:huber:InvalidThreshold','M must be a finite nonnegative real threshold.')
end
if min(size(x))==1
    x = x(:);
    if isvector(M)
        M = M(:);
    end
end
M = double(M);
if isscalar(M)
    M = repmat(M,size(x));
elseif ~isequal(size(M),size(x))
    error('YALMIP:huber:SizeMismatch','M must be scalar or the same size as x.')
end
