function varargout = asec(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.forbidden = [-1 1];
        operator.range = [0 pi];
        operator.inflection = [-inf 1 0 -1];
        operator.bounds = @bounds;
        operator.derivative = @(x)(1./(abs(x).*sqrt(x.^2-1)));

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
% The principal real branch increases on each side of the open gap.
% When both sides are possible, -1 and 1 attain the two range limits.
if xL <= -1 && xU >= 1
    L = 0;
    U = pi;
elseif xL <= -1
    L = asec(xL);
    U = asec(min(xU,-1));
elseif xU >= 1
    L = asec(max(xL,1));
    U = asec(xU);
else
    L = inf;
    U = -inf;
end
