function varargout = SIGN(varargin)
%SIGN (overloaded)
% Give expressions that can change sign finite bounds. Integer arguments
% have an exact zero branch. For continuous arguments, the closed branches
% meet at zero, where a strict sign test cannot be enforced by an MILP.

switch class(varargin{1})

    case 'sdpvar' 
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char' 
        switch varargin{1}
            case {'graph','exact','integer'}

                t = varargin{2};
                [X,discrete] = normalizeDiscreteRows(varargin{3});
                
                [M,m] = signBranchBounds(X,'sign');
                if m>0
                    F = (t==1);
                elseif M<0
                    F = (t==-1);
                elseif m==0 && M==0
                    F = (t==0);
                else
                    % Select [m,-gap], {0} or [gap,M]. Both selectors
                    % are zero precisely on the zero branch.
                    gap = double(discrete);
                    negative = 0;
                    positive = 0;
                    if m<0
                        negative = binvar(1);
                    end
                    if M>0
                        positive = binvar(1);
                    end
                    F = [negative+positive<=1, t==positive-negative, ...
                        m*negative+gap*positive <= X <= M*positive-gap*negative];
                end

                varargout{1} = F;
                varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{3} = varargin{3};

            otherwise
                error('SDPVAR/SIGN called with CHAR argument?');
        end
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
