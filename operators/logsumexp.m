function varargout = logsumexp(varargin)
%LOGSUMEXP
%
% y = LOGSUMEXP(x)
%
% Computes/declares log of sum of exponentials log(sum(exp(x)))
%
% Implemented as either evalutation based-nonlinear operator, or
% represented using exponential cones depending on solver. Hence, the
% convexity of this function is exploited to perform convexity analysis and
% rigorous modelling. 
%
% See also ENTROPY, CROSSENTROPY, KULLBACKLEIBLER, PEXP, EXPCONE

switch class(varargin{1})

    case 'double'
        x = varargin{1};
        if isempty(x)
            varargout{1} = log(sum(exp(x)));
            return
        end
        if isreal(x) && isvector(x) && numel(x)==2 && all(isfinite(x))
            % In particular softplus(x) uses the pair [0;x]. Adding
            % exp(-abs(x)) to one first would lose the negative tail.
            varargout{1} = max(x) + log1p(exp(-abs(x(1)-x(2))));
            return
        end
        if isreal(x) && ismatrix(x)
            % Remove one maximum before summing. The other terms may
            % be too small to affect 1 + sum(exp(x-shift)).
            if isrow(x)
                x = x(:);
            end
            [shift,k] = max(x,[],1);
            z = exp(bsxfun(@minus,x,shift));
            z(k+size(x,1)*(0:size(x,2)-1)) = 0;
            y = shift + log1p(sum(z,1));
            y(isinf(shift)) = shift(isinf(shift));
            varargout{1} = y;
        else
            shift = max(x);
            shift(~isfinite(shift)) = 0;
            varargout{1} = shift + log(sum(exp(bsxfun(@minus,x,shift))));
        end
        
    case 'sdpvar'

        if min(size(varargin{1}))>1
            x = varargin{1};
            y = cell(1,size(x,2));
            for i = 1:size(x,2)
                % A constant column has no variable for a callback.
                y{i} = logsumexp(x(:,i));
            end
            varargout{1} = horzcat(y{:});
        elseif max(size(varargin{1}))==1
            varargout{1} = varargin{1};
        else
            varargout{1} = yalmip('define',mfilename,varargin{1});
        end

    case 'char'
              
        operator = CreateBasicOperator('convex','callback');        
        operator.bounds = @bounds;
        operator.derivative = @derivative;
        operator.convexhull = @convexhull;
                
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function df=derivative(x)

if isa(x,'sdpvar')
    % A symbolic max introduces a kink into an otherwise smooth gradient.
    % Normalize again in case a large common shift hides the log of the sum.
    z = exp(x-logsumexp(x));
else
    z = exp(bsxfun(@minus,x,max(x)));
end
df = bsxfun(@rdivide,z,sum(z));
function [L, U] = bounds(xL,xU)

L = logsumexp(xL);
U = logsumexp(xU);

function [Ax, Ay, b, K] = convexhull(xL,xU)
xL = xL(:);
xU = xU(:);
n = length(xL);
c = xL/2+xU/2;
% The supporting plane at c has softmax weights. Its offset is the
% negative entropy, independent of the common shift of the inputs.
p = derivative(c);
Ax = p';
Ay = -1;
b = sum(p(p>0).*log(p(p>0)));

% Shift before exponentiating. Secants overestimate each exponential,
% and the tangents to log at q overestimate the log of their sum.
shift = max(xU);
width = xU-xL;
if isfinite(shift) && all(isfinite(width))
    free = width>0;
    alpha = zeros(n,1);
    alpha(free) = -exp(xU(free)-shift).*expm1(-width(free))./width(free);
    q = sum(exp([xL c xU]-shift),1);
    q = q(q>=realmin)';
    % Use both endpoints to cover rounding of the secant slopes.
    gamma = max(exp(xL-shift)-alpha.*xL,exp(xU-shift)-alpha.*xU);
    Ax = [Ax;-bsxfun(@rdivide,alpha',q)];
    Ay = [Ay;ones(length(q),1)];
    b = [b;shift+log(q)-1+sum(gamma)./q];
end

% logsumexp(x) <= max(x)+log(n) <= sum(x)-(n-1)*min(xL)+log(n).
Ax = [Ax;-ones(1,n)];
Ay = [Ay;1];
b = [b;log(n)-(n-1)*min(xL)];
if all(isfinite([xL;xU]))
    % Include rounding of the shifted offsets at the input scale.
    b = b+8*eps(max(abs([xL;xU])));
end
keep = all(isfinite([Ax b]),2);
Ax = Ax(keep,:);
Ay = Ay(keep);
b = b(keep);
K.f = 0;
K.l = length(b);
