function varargout = sumabsk(varargin)
%SUMABSK Sum of the k largest absolute entries or absolute eigenvalues.
%
% s = sumabsk(X,k,w)
%
% X must be a vector or a symmetric matrix. The optional weights must be
% nonnegative and nonincreasing. A scalar weight applies to every selected
% magnitude.
%
% See also SUMK

[varargout{1:nargout}] = sumk_internal(mfilename,varargin{:});
