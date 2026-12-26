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
    df = [x(2);-x(1)]./(x(1)^2+x(2)^2);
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
