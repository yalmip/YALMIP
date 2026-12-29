function varargout = pow10(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if isreal(varargin{1})
            varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        else
            varargout{1} = exp(log(10)*varargin{1});
        end

    case 'char'
        
        operator = CreateBasicOperator('convex','increasing','positive','callback');        
        operator.derivative = @(x)(log(10)*pow10(x));

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
