function varargout = ellipke(varargin)

switch class(varargin{1})
    
    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        
    case 'char'
        
        operator = CreateBasicOperator('convex','increasing','positive','callback');
        operator.derivative = @derivative;
        operator.domain = [0 1];
        operator.range = [pi/2 inf];
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};
        
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function d = derivative(m)
% K'(m) = (E(m)/(1-m)-K(m))/(2*m). Avoid cancellation near zero.
if isa(m,'sdpvar')
    % The small-argument series is selected at evaluation time.
    d = blackbox(m,@derivative);
    return
end
d = zeros(size(m));
small = abs(m)<1e-5;
d(small) = pi/8 + m(small).*(9*pi/64 + m(small)*(75*pi/512));
d(m==1) = inf;
regular = ~small & m~=1;
if any(regular(:))
    x = m(regular);
    [K,E] = ellipke(x);
    d(regular) = (E./(1-x)-K)./(2*x);
end
