function varargout = cot(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)(-csc(x).^2);
        operator.bounds = @bounds;
        operator.inversebounds = @inversebounds;
        operator.singularity = [0 -inf inf];

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
% Cotangent decreases between consecutive poles. At zero only the
% limit from inside the interval contributes to the enclosure.
if xL==0 && xU==0
    L = inf;
    U = -inf;
elseif xL==0 && xU<pi
    L = cot(xU);
    U = inf;
elseif xU==0 && xL>-pi
    L = -inf;
    U = cot(xL);
elseif ceil(xL/pi) > floor(xU/pi)
    L = cot(xU);
    U = cot(xL);
else
    L = -inf;
    U = inf;
end

function [xL,xU] = inversebounds(fL,fU,xL,xU)
% Across a single pole the two images are (-Inf,cot(xL)] and
% [cot(xU),Inf). A bounded output may exclude both branches.
if xU-xL < pi && xL~=0 && xU~=0 && fL>cot(xL) && fU<cot(xU)
    xL = inf;
    xU = -inf;
end
