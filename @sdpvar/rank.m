function varargout=rank(varargin)
%RANK (overloaded)
% RANK(X,tol) counts singular values above a fixed numerical threshold.
% Use RANK(X) for exact rank constraints.

% *************************************************************************
% This file defines a nonlinear operator for YALMIP
% Rank is a bit non-standard, so don't look here to learn
% % ***********************************************************************
switch class(varargin{1})

    case 'double' 
        % SHOULD NEVER HAPPEN, THIS SHOULD BE CAUGHT BY BUILT-IN
        error('Overloaded SDPVAR/RANK CALLED WITH DOUBLE. Report error')

    case 'sdpvar' 
        if nargin==1
            varargout{1} = yalmip('define',mfilename,varargin{1});
        else
            tol = varargin{2};
            if nargin~=2 || ~isnumeric(tol) || ~isreal(tol) || ...
                    ~isscalar(tol) || ~isfinite(tol) || tol<0
                error('YALMIP:rank:InvalidTolerance','RANK tolerance must be a nonnegative finite scalar.');
            end
            % Thresholding singular values is distinct from the exact
            % rank constraints recognized by the SDP conversion.
            varargout{1} = blackbox(varargin{1},@(X)rank(X,tol));
        end

    case 'char'
        varargout{1} = lmi([]);
        properties = struct('convexity','none','monotonicity','none','definiteness','none','model','exact');
        varargout{2} = properties;
        varargout{3} = varargin{3};

    otherwise
        error('Strange type on first argument in SDPVAR/RANK');
end
