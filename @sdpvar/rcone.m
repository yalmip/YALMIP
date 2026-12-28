function y = rcone(z,x,y)
%RCONE Defines a rotated second order cone constraint ||z||^2<=2xy, x,y>=0
%
% Input
%    z       : real or complex column vector
%    x,y     : real scalar doubles or SDPVAR objects
%
% Example
%
%    F = (rcone(z,x,y)) 
%
% See also CONE


if size(z,2)>1
  error('z must be a column vector')
end

if numel(x)~=1 || numel(y)~=1
    error('YALMIP:rcone:InvalidAxis','Both rotated cone axes must be scalars.')
end

y = [x;y;z];
if ~isreal(y)
    if nnz(imag(y.basis(1:2,:)))
        error('YALMIP:rcone:ComplexAxis','Both rotated cone axes must be real.')
    end
    % Keep both axes in place when splitting the norm argument.
    y = [real(y);imag(z)];
end
y.typeflag = 5;
y = lmi(y);
