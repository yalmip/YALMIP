function varargout = sumk(varargin)
%SUMK Sum of the k largest entries of a vector or eigenvalues of a symmetric matrix.
%
% s = sumk(X,k,w)
%
% The optional weights must be nonnegative and nonincreasing. A scalar
% weight applies to every selected value.
%
% See also SUMABSK

[varargout{1:nargout}] = sumk_internal(mfilename,varargin{:});
