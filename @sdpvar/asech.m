function varargout = asech(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('positive','decreasing','callback');
        operator.domain = [0 1];
        operator.bounds = @bounds;
        operator.inflection = [0 1 1/sqrt(2) -1];
        operator.derivative = @(x)(-1./(x.*sqrt(1-x.^2)));
        operator.singularity = [0 inf inf];

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L, U] = bounds(xL,xU)
if xU<=0 || xL>1
    L = inf;
    U = -inf;
else
    L = asech(min(xU,1));
    if xL<=0
        U = inf;
    else
        U = asech(xL);
    end
end
