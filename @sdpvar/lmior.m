function varargout = lmior(varargin)
% Compatibility with models saved using the former list OR operator.
[varargout{1:nargout}] = constraintDisjunction(varargin{:});
