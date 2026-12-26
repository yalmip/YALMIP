function varargout = expexpintinv(varargin)

switch class(varargin{1})

    case 'double'
        varargout{1} = scaledIntegral(varargin{1},0);
        
    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'
        
        operator = CreateBasicOperator('concave','increasing','positive','callback');
        operator.derivative = @derivative;
        operator.range = [0 inf];
        operator.domain = [0 inf];
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function d = derivative(z)
if isa(z,'sdpvar')
    d = blackbox(z,@derivative,'derivative',@(x)scaledIntegral(x,2));
else
    d = scaledIntegral(z,1);
end

function y = scaledIntegral(z,order)
if isa(z,'sdpvar')
    y = blackbox(z,@(x)scaledIntegral(x,order));
    return
end
y = zeros(size(z));
small = isreal(z) & z>=0 & z<=0.01;
if any(small(:))
    % For z>=0, f(z) = z * integral_0^inf exp(-t)/(1+z*t) dt.
    % Expand the denominator to avoid Inf*0 and cancellation in f'.
    % At z=0.01 the first omitted term of f' is below 1e-18.
    x = z(small);
    p = ones(size(x));
    for k = 16:-1:1
        ratio = k+order;
        if order==2
            ratio = ratio*(k+1)/k;
        end
        p = 1-ratio*x.*p;
    end
    if order==0
        p = x.*p;
    elseif order==2
        % f'' = -2 + 12*z - 72*z^2 + ...
        p = -2*p;
    end
    y(small) = p;
end
if any(~small(:))
    x = z(~small);
    p = exp(1./x).*expint(1./x);
    if order>=1
        p = (1-p./x)./x;
        p(x==inf) = 0;
    end
    if order==2
        p = ((1-p)./x-2*p)./x;
    end
    y(~small) = p;
end
