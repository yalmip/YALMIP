function varargout = cosh(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if isreal(varargin{1})
            varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        else
            a = real(varargin{1});
            b = imag(varargin{1});
            varargout{1} = cosh(a).*cos(b) + 1i*(sinh(a).*sin(b));
        end

    case 'char'

        operator = CreateBasicOperator('convex','positive','even','callback');                
        operator.derivative = @(x)(sinh(x));
        operator.stationary = [0 1];

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
