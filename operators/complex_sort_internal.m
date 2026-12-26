function varargout = complex_sort_internal(x,dim,direction,varargin)
% Return real components so downstream REAL and IMAG preserve the order.
if ischar(x)
    error('YALMIP:sort:ComplexModel', ...
        'The mixed-integer SORT model requires a real argument.')
end
[y,k] = sort(x,dim,direction);
varargout{1} = [real(y(:));imag(y(:));k(:)];
