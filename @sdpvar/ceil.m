function varargout=ceil(varargin)
%CEIL (overloaded)

switch class(varargin{1})
    
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        x = varargin{1};
        if isIntegerAffineArgument(x,false)
            varargout{1} = x;
            return
        end
        dim = size(x);
        x = reshape(x,prod(dim),1);
        y = [];
        for i = 1:prod(dim)
            xi = extsubsref(x,i);
            if isnumeric(xi)
                y = [y;ceil(xi)];
            else
                y = [y;yalmip('define',mfilename,xi)];
            end
        end
        y = reshape(y,dim);
        varargout{1} = y;
        
    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
        switch varargin{1}
            case {'milp','graph','exact'}
                % Description using epigraphs
                t = varargin{2};
                X = varargin{3};
                
                if isIntegerAffineArgument(X,true)
                    F = (t == X);
                else
                    F = [X <= t <= X+1, integer(t)];
                    [M,m,unbounded] = derivebounds(X);
                    if ~unbounded
                        F = [F, ceil(m) <= t <= ceil(M)];
                    end
                end
                        
                varargout{1} = F;
                varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{3} = X;
                
            otherwise
                error('SDPVAR/CEIL called with CHAR argument?');
        end
    otherwise
        error('Strange type on first argument in SDPVAR/CEIL');
end
