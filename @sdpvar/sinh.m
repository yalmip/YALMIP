function varargout = sinh(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if isreal(varargin{1})
            varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        else
            a = real(varargin{1});
            b = imag(varargin{1});
            varargout{1} = sinh(a).*cos(b) + 1i*(cosh(a).*sin(b));
        end
 
    case 'char'

        operator = CreateBasicOperator('increasing','odd','callback');        
        operator.derivative = @(x)(cosh(x));
        operator.inflection = [-inf -1 0 1];

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
