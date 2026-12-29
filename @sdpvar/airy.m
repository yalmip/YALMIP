function varargout = airy(varargin)

switch class(varargin{1})

    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');                        
        operator.derivative = @derivative;
        operator.range = [-4.1901547803e-01 5.35656656014e-01];
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function d = derivative(x)
if isa(x,'sdpvar')
    % Ai''(x) = x*Ai(x). Keep the numeric selector out of SDPVAR dispatch.
    d = blackbox(x,@derivative,'derivative',@(z)z.*airy(z));
else
    d = airy(1,x);
end
