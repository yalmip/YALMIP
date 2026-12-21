function varargout = cot(varargin)

switch class(varargin{1})

    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)(-csc(x).^2);
        operator.bounds = @bounds;

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
% Cotangent decreases between consecutive poles at k*pi.
if ceil(xL/pi) > floor(xU/pi)
    L = cot(xU);
    U = cot(xL);
else
    L = -inf;
    U = inf;
end
