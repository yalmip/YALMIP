function X=fft(x,N)
%FFT (overloaded)

if min(size(x)) > 1
    error('FFT currently only supported for vectors');
end

if nargin == 1 || isempty(N)
    N = length(x);
end

X = transformFourierBasis(x,N,@fft);
