function X = ifft(x,N)
%IFFT (overloaded)
if min(size(x))>1
    error('IFFT currently only supported for vectors');
end
if nargin<2 || isempty(N)
    N = length(x);
end
X = transformFourierBasis(x,N,@ifft);
