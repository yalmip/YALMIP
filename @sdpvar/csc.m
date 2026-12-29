function varargout = csc(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)(-csc(x).*cot(x));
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
if xL==0 && xU==0
    L = inf;
    U = -inf;
elseif xL==0 && xU<pi
    L = csc(min(xU,pi/2));
    U = inf;
elseif xU==0 && xL>-pi
    L = -inf;
    U = csc(max(xL,-pi/2));
elseif ceil(xL/pi) <= floor(xU/pi)
    L = -inf;
    U = inf;
else
    values = csc([xL xU]);
    % A pole-free interval contains at most one stationary point.
    if ceil((xL-pi/2)/pi) <= floor((xU-pi/2)/pi)
        values(end+1) = sign(values(1));
    end
    L = min(values);
    U = max(values);
end

function [xL,xU] = inversebounds(fL,fU,xL,xU)
% Opposite signs on a span below pi/2 imply one pole and no
% stationary point. Each branch extends from its endpoint to infinity.
if xU-xL < pi/2 && xL~=0 && xU~=0
    a = csc(xL);
    b = csc(xU);
    if sign(a)~=sign(b) && fL>min(a,b) && fU<max(a,b)
        xL = inf;
        xU = -inf;
    end
end
