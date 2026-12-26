function varargout = logistic(varargin)
% LOGISTIC  Returns logistic function 1./(1+exp(-x))
%
% y = LOGISTIC(x)
%
% For a real vector x, LOGISTIC returns (1+exp(-x)).^-1

switch class(varargin{1})

    case 'double'
        x = varargin{1};
        if isreal(x)
            t = exp(-abs(x));
            y = 1./(1+t);
            negative = x<0;
            y(negative) = t(negative)./(1+t(negative));
            varargout{1} = y;
        else
            varargout{1} = 1./(1+exp(-x));
        end

    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'
        
        operator = CreateBasicOperator('increasing','positive','callback');        
        operator.derivative = @derivative;
        operator.inverse    = @(x)(log(x)-log1p(-x));
        operator.inflection = [-inf 1 0 -1];
        operator.range = [0 1];

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function g = derivative(x)
if isa(x,'sdpvar')
    % A smooth symbolic expression permits higher derivatives at zero.
    g = logistic(x).*logistic(-x);
    return
end
% The positive tail still has a nonzero slope when logistic(x) rounds to 1.
t = exp(-abs(x));
g = t./(1+t).^2;
