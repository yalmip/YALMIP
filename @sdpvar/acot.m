function varargout = acot(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');  
        operator.monotonicity = @monotonicity;   
        operator.bounds = @bounds;
        operator.inversebounds = @inversebounds;
        operator.derivative = @(x)(-(1 + x.^2).^-1);
        operator.range = [-pi/2 pi/2];
        operator.inflection = [-inf -1 0 1];
        operator.discontinuity = [0 -pi/2 pi/2];

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
if xL<0 && xU>=0
    L = -pi/2;
    U = pi/2;
else
    L = endpoint(xU);
    U = endpoint(xL);
end

function y = endpoint(x)
% A zero bound from negating an inequality can carry a minus sign.
% MATLAB's acot(-0.0) gives the left limit instead of the value at zero.
if x==0
    y = pi/2;
else
    y = acot(x);
end

function [xL,xU] = inversebounds(fL,fU,xL,xU)
% On [xL,0) values are at most acot(xL). On [0,xU] they are at
% least acot(xU), including the isolated value acot(0) = pi/2.
if xL<0 && xU>=0
    if fL>acot(xL)
        xL = 0;
        if fU<endpoint(xU)
            xL = inf;
            xU = -inf;
        end
    elseif fU<endpoint(xU)
        xU = 0;
    end
end

function mono = monotonicity(xL,xU)
if xL >= 0 || xU < 0
    mono = 'decreasing';
else
    mono = 'none';
end
