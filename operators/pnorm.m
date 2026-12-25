function varargout = pnorm(varargin)
%PNORM P-Norm of SDPVAR variable with convexity knowledge
%
% PNORM is used if your goal is to obtain a convex conic model model, since
% the function PNORM is implemented using conic epigrapraphs.
% (For p/q ==1,2,inf you should use the overloaded norm)
%
% t = pnorm(x,p/q), p/q >= 1
%
% By default pnorm is implemented using SOCP-represented cpower, which adds
% a large number of variables and constraints, in particular if p and q are
% large.
%
% An alternative is available if you have a power cone solver
%
% t = pnorm(x,p,'power')
%
% Note that this model is not based on a rational representation of the power

switch class(varargin{1})
    
    case 'double'
        x = abs(varargin{1});
        p = varargin{2};
        if isempty(x) || p==1
            varargout{1} = sum(x);
        elseif p==inf
            varargout{1} = max(x);
        else
            scale = max(x);
            scale(scale==0 | ~isfinite(scale)) = 1;
            varargout{1} = scale.*sum(bsxfun(@rdivide,x,scale).^p).^(1/p);
        end

    case {'gem', 'sgem'}
        varargout{1} = sum(abs(varargin{1}).^varargin{2}).^(1/varargin{2});
        
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        X = varargin{1};
        [n,m] = size(X);
        if isreal(X) & min(n,m)==1
            if varargin{2}==1 || varargin{2}==inf
                varargout{1} = norm(X,varargin{2});
            elseif varargin{2}>=1
                varargout{1} = yalmip('define',mfilename,varargin{:});
            else
                error('PNORM only applicable for p>=1');
            end
        else
            error('PNORM can only be applied to real vectors.');
        end
        
    case 'char' % YALMIP send 'model' when it wants the epigraph or hypograph
        if isequal(varargin{1},'graph')
            t = varargin{2}; % Second arg is the extended operator variable
            X = varargin{3}(:);
            p = varargin{4};
            if nargin > 4
                method = varargin{5};
            else
                method = 'socp';
            end
            
            switch method
                case 'power'
                    
                    n = length(X);
                    r = sdpvar(1,n);
                    F = [sum(r) == t, 
                         pcone([r;
                                repmat(t,1,n);
                                X(:)';
                                repmat(1/p,1,n)])];
                    
                case 'socp'
                    % |xi|^l <= t^(l-m)*si^m, sum(si) <= t. The last
                    % cone in detset already bounds both signs of xi.
                    [l,m] = rat(p);
                    w = 2^ceil(log2(l));
                    s = sdpvar(length(X),1);
                    F = [sum(s)<=t,s>=0];
                    v = X;
                    if w>l || l==1
                        % The extra factors in a padded tree must be nonnegative.
                        v = sdpvar(length(X),1);
                        F = [F,-v<=X<=v];
                    end
                    for i = 1:length(X)
                        factors = [repmat(t,1,l-m) repmat(s(i),1,m)];
                        if w>l
                            factors = [factors repmat(v(i),1,w-l)];
                        end
                        F = [F,detset(v(i),factors)];
                    end
                otherwise
                    error('Unknown method selected in pnorm (should be power or socp)');
            end
            
            varargout{1} = F;
            varargout{2} = struct('convexity','convex','monotonicity','none','definiteness','positive','model','graph');
            varargout{3} = X;
        end
    otherwise
end
