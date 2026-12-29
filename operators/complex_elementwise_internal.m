function varargout = complex_elementwise_internal(varargin)
% Keep the two real components separate so that real, imag and conjugate
% transpose also work on the output of a complex elementary function.
switch class(varargin{1})
    case 'sdpvar'
        X = varargin{1};
        name = varargin{2};
        entries = cell(numel(X),1);
        for k = 1:numel(X)
            z = X(k);
            if isnumeric(z)
                entries{k} = feval(name,z);
            else
                pair = [real(z);imag(z)];
                a = yalmip('define',mfilename,pair,name,1);
                b = yalmip('define',mfilename,pair,name,2);
                entries{k} = a+1i*b;
            end
        end
        varargout{1} = reshape(vertcat(entries{:}),size(X));
    case 'double'
        pair = varargin{1};
        z = complex(pair(1),pair(2));
        y = feval(varargin{2},z);
        if varargin{3}==1
            varargout{1} = real(y);
        else
            varargout{1} = imag(y);
        end
    case 'char'
        name = varargin{4};
        part = varargin{5};
        op = CreateBasicOperator('callback');
        op.derivative = @(x)componentGradient(x,name,part);
        varargout{1} = [];
        varargout{2} = op;
        varargout{3} = varargin{3};
end

function g = componentGradient(x,name,part)
% The Cauchy-Riemann equations give both gradients from the complex
% derivative wherever the principal branch is analytic.
z = x(1)+1i*x(2);
switch name
    case 'tan'
        d = 1+tan(z)^2;
    case 'tanh'
        d = 1-tanh(z)^2;
    case 'cot'
        d = -csc(z)^2;
    case 'csc'
        d = -csc(z)*cot(z);
    case 'sec'
        d = sec(z)*tan(z);
    case 'coth'
        d = -csch(z)^2;
    case 'csch'
        d = -csch(z)*coth(z);
    case 'sech'
        d = -sech(z)*tanh(z);
    case {'asin','acos','asinh','acosh','atan','atanh','log', ...
            'acot','acsc','asec','acoth','acsch','asech'}
        % Differentiate the inverse on its own branch. This also avoids
        % taking a complex square root of an SDPVAR expression.
        switch name
            case 'asin'
                den = cos(asin(z));
            case 'acos'
                den = -sin(acos(z));
            case 'asinh'
                den = cosh(asinh(z));
            case 'acosh'
                den = sinh(acosh(z));
            case 'atan'
                den = 1+z^2;
            case 'acot'
                den = -(1+z^2);
            case {'atanh','acoth'}
                den = 1-z^2;
            case 'acsc'
                den = -z*cot(acsc(z));
            case 'asec'
                den = z*tan(asec(z));
            case 'acsch'
                den = -z*coth(acsch(z));
            case 'asech'
                den = -z*tanh(asech(z));
            case 'log'
                den = z;
        end
        if isnumeric(den)
            d = 1/den;
        else
            d = conj(den)/real(den*conj(den));
        end
end
if part==1
    g = [real(d);-imag(d)];
else
    g = [imag(d);real(d)];
end
