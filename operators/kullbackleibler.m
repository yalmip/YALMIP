function varargout = kullbackleibler(varargin)
% KULLBACKLEIBLER
%
% y = KULLBACKLEIBLER(x,y)
%
% Computes/declares the convex Kullback-Leibler divergence sum(x.*log(x./y))
% Alternatively -sum(x.*log(y/x)), i.e., negated perspectives of log(y)
% Each term is zero at x=0,y>=0 and +Inf outside the closed domain.
%
% See also ENTROPY, CROSSENTROPY, LOGSUMEXP, PLOG, PEXP, EXPCONE

if nargin==2 && ~ischar(varargin{1})
    x = varargin{1}(:);
    y = varargin{2}(:);
    if numel(x)~=numel(y)
        if numel(x)==1
            x = repmat(x,numel(y),1);
        elseif numel(y)==1
            y = repmat(y,numel(x),1);
        else
            error('YALMIP:kullbackleibler:SizeMismatch','Expected equal lengths or a scalar argument.')
        end
    end
    if isa(x,'sdpvar') || isa(y,'sdpvar')
        varargout{1} = yalmip('define',mfilename,[x;y]);
        return
    end
end

switch class(varargin{1})

    case 'double'    
        if nargin == 1
            z = varargin{1};
            z = reshape(z,[],2);
            x = z(:,1);
            y = z(:,2);
        end
        if any(x<0 | y<0 | (x>0 & y==0))
            varargout{1} = inf;
            return
        end
        keep = x~=0;
        x = x(keep);
        y = y(keep);
        % Avoid overflow of x/y, preserving accuracy near x=y.
        l = log(x)-log(y);
        near = abs(x-y)<=y/2;
        l(near) = log1p((x(near)-y(near))./y(near));
        varargout{1} = sum(x.*l);

    case 'char'

        operator = CreateBasicOperator('convex','callback');
        operator.range = [-inf inf];
        operator.domain = [0 inf];       
        operator.derivative = @derivative;

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function df = derivative(x)
z = reshape(x,[],2);
x = z(:,1);
y = z(:,2);
if isnumeric(z)
    % At the origin, x-y supports the closed perspective. Keep logical
    % indexing out of the symbolic derivative on the positive domain.
    origin = x==0 & y==0;
    x(origin) = 1;
    y(origin) = 1;
end
df = [1+(log(x)-log(y));-x./y];
