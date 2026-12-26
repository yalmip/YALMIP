function varargout=round(varargin)
%ROUND (overloaded)
% ROUND(X,N) rounds to N decimal places. Negative N rounds to the
% left of the decimal point. At a half step either adjacent value can
% satisfy the closed MILP bounds for a continuous argument. For scaled
% integer inputs that can change sign, supply finite bounds to resolve ties.

switch class(varargin{1})
    
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        x = varargin{1};
        n = 0;
        if nargin>1
            n = varargin{2};
            if nargin~=2 || ~isnumeric(n) || ~isscalar(n) || ~isreal(n) || ...
                    ~isfinite(n) || n~=fix(n) || ~isfinite(10^abs(double(n)))
                error('YALMIP:round:InvalidPrecision', ...
                    'ROUND supports a single integer decimal precision with finite scale.')
            end
            n = double(n);
        end
        if n>=0 && isIntegerAffineArgument(x,false)
            varargout{1} = x;
        else
            varargout{1} = InstantiateElementWise(mfilename,x,n);
        end
        
    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
        switch varargin{1}
            case {'milp','graph','exact'}
                t = varargin{2};
                X = varargin{3};
                n = varargin{4};
                scale = 10^max(n,0);
                step = 10^max(-n,0);
                [a,d,discrete] = discreteScalarRatio(scale*X,step);
                [M,m] = affineScalarBounds(a);
                if discrete && d==1
                    F = (t==X);
                elseif m==M
                    F = (t==round(m/d)*step/scale);
                else
                    if n==0
                        q = t;
                        F = integer(q);
                    else
                        q = intvar(1);
                        F = (scale*t==step*q);
                    end
                    halfSteps = discrete && mod(d,2)==0;
                    if halfSteps && (m>=0 || M<=0 || (isfinite(m) && isfinite(M)))
                        % Only even denominators admit half steps. Round
                        % ties away from zero on either side of the origin.
                        if m>=0
                            positive = 1;
                        elseif M<=0
                            positive = 0;
                        else
                            positive = binvar(1);
                            F = [F,m*(1-positive)<=a<=M*positive];
                        end
                        F = [F,-d/2+1-positive <= a-d*q <= d/2-positive];
                    else
                        if halfSteps
                            warning('YALMIP:round:UnboundedTies', ...
                                'Supply finite bounds on the argument of ROUND to enforce ties away from zero.')
                        end
                        F = [F,-d/2 <= a-d*q <= d/2];
                    end
                    if isfinite(m)
                        F = [F,round(m/d) <= q];
                    end
                    if isfinite(M)
                        F = [F,q <= round(M/d)];
                    end
                end
                                 
                varargout{1} = F;
                varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{3} = X;
                
            otherwise
                error('SDPVAR/ROUND called with CHAR argument?');
        end
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
