function varargout = sech(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('bell-shape','callback');        
        operator.derivative = @(x)(-tanh(x).*sech(x)); 
        operator.stationary = [0 1];
        t = acosh(sqrt(2));
        operator.inflection = [-inf 1 -t -1 t 1];
        operator.range = [0 1];
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
