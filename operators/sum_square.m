function varargout = sum_square(varargin)

switch class(varargin{1})

    case 'double'
        x = varargin{1};
        varargout{1} = x(:)'*x(:);
        
    case 'sdpvar'
        x = varargin{1};
        if ~isreal(x)
            % Differentiate the squared magnitude in real coordinates.
            x = [real(x(:));imag(x(:))];
        end
        varargout{1} = yalmip('define',mfilename,x);

    case 'char'

        operator = CreateBasicOperator('convex','positive','callback');
        operator.range = [0 inf];
        operator.domain = [-inf inf];                
        operator.derivative = @(x)(2*x);
        operator.bounds = @bounds;
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU);
pass0 = xU > 0 & xL < 0;
low   = min([xL.^2 xU.^2],[],2);
high  = max([xL.^2 xU.^2],[],2);
low(pass0) = 0;
L = sum(low);
U = sum(high);
