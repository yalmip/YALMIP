function varargout = atan2_internal(varargin)

switch class(varargin{1})

    case 'double' 
        
        varargout{1} = atan2(varargin{1}(1),varargin{1}(2));

    case 'char'
        
        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)derivative(x);
        operator.range = [-pi pi];
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};
        
    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function df = derivative(x)

if isa(x,'sdpvar')
    % Keep scaling in the numerical evaluator even for symbolic Jacobians.
    df = blackbox(x,@derivative,'derivative',@secondDerivative);
    return
end
% Scale before squaring to avoid overflow and underflow. The callback
% argument order is [y,x], so the numerator is [x;-y].
scale = max(abs(x));
if scale==0
    % The derivative at the origin is undefined.
    df = [0 ; 0];
else
    y = x(1)/scale;
    z = x(2)/scale;
    df = ([z;-y]/(y*y+z*z))/scale;
end

function H = secondDerivative(x)
g = derivative(x);
a = 2*g(1)*g(2);
b = g(2)^2-g(1)^2;
H = [a b;b -a];
