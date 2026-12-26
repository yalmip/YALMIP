function varargout = or(varargin)
%OR (overloaded)
[varargout{1:nargout}] = constraintDisjunction(varargin{:});
