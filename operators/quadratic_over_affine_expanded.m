function varargout=quadratic_over_affine_expanded(varargin)
%quadratic_over_affine (internal)

switch class(varargin{1})
    case 'double'
        v = varargin{1};
        varargout{1} = sum(v(1:end-1).^2)/v(end);
        
    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
        v = varargin{3};
        switch varargin{1}
            case 'graph'
                % Description using epigraphs
                t = varargin{2};
                q = v(1:end-1);
                y = v(end);
                varargout{1} = [cone([2*q;t-y],t+y)];
                varargout{2} = CreateBasicOperator('convex','positive','graph');
                varargout{3} = v;
              
            case {'exact','integer','callback'}
                
                varargout{1} = [];
                varargout{2} = CreateBasicOperator('positive','callback');
                varargout{2}.derivative = @derivative;
                varargout{3} = v;

            otherwise
                error([upper(mfilename) ' called with weird argument']);
        end
    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function df = derivative(v)
r = v(1:end-1)/v(end);
df = [2*r(:);-sum(r(:).^2)];
