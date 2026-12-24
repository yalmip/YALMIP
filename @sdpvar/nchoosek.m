function varargout=nchoosek(varargin)
%NCHOOSEK (overloaded)

switch class(varargin{1})
    
    case 'double'
        error('Overloaded SDPVAR/NCHOOSEK CALLED WITH DOUBLE. Report error')
        
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        if nargin ~=2
            error('Expecting two arguments')
        end
        
        k = varargin{2};
        if isa(k,'sdpvar')
            error('SDPVAR/NCHOOSEK currently only supported for fixed k');
        end
        
        validateattributes(k,{'numeric'},{'real','scalar','finite','integer','nonnegative'});
        varargout{1} = InstantiateElementWise('nchoosek_internal',varargin{1},double(k));

    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
        
        t = varargin{2};
        n = varargin{3};
        k = varargin{4};
        
        [U,L] = affineScalarBounds(n);
        if ~isfinite(U)
            error('YALMIP:nchoosek:Unbounded','NCHOOSEK requires a finite upper bound on N.');
        end
        L = max(0,ceil(L));
        U = floor(U);
        if U<L
            F = [L<=n<=U,t==0];
        elseif L==U
            F = [n==L,t==nchoosek_internal(L,k)];
        else
            % Index by position, including when N starts at zero or has
            % a large offset but few possible values.
            range = L:U;
            values = nchoosek_internal(range,k);
            z = binvar(length(range),1);
            F = [n == range*z, t == values*z, sum(z)==1];
        end
        
        varargout{1} = F;
        varargout{2} = struct('convexity','none','monotonicity','increasing','definiteness','positive','model','integer');
        varargout{3} = n;
    otherwise
        error('Strange type on first argument in SDPVAR/NCHOOSEK');
end
