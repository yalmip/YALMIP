function y = cone(Axplusb,cxplusd)
%CONE Defines a second order cone constraint norm(z,2)<=x
%
% Input
%    z       : Linear SDPVAR object.
%    x       : Real linear scalar SDPVAR object
%
% Example
%
% Standard SOCP constraint normally conveniently written as norm(z,2)<=x
% where z is a vector and x is a scalar 
%    F = cone(z,x)
%
% Alternative syntax with only one argument is also possible
%    F = cone(z)
% This is equivalent to cone(z(2:end),z(1))
%
% To quickly define several cones, the argument can be a matrix, and the
% command is then short-hand for 
% for i = 1:size(z,2);F = [F,cone(z(:,i))];end 
% The code will however run much faster than the non-vectorized version
%
% See also  @SDPVAR/EXPCONE, @SDPVAR/PCONE, @SDPVAR/NORM

[n,m] = size(Axplusb);
if nargin == 2
    if min(n,m)>1
        error('z must be a vector')
    end
    if prod(size(cxplusd))>1
        error('x must be a scalar')
    end
    if ~isreal(cxplusd)
        if nnz(imag(getbase(cxplusd)))
            error('YALMIP:cone:ComplexAxis','The cone axis must be real.')
        end
        cxplusd = real(cxplusd);
    end
    if n<m
        Axplusb = Axplusb.';
    end
    if ~isreal(Axplusb)
        Axplusb = [real(Axplusb);imag(Axplusb)];
    end
elseif ~isreal(Axplusb)
    % In the stacked syntax each column has its own real first entry.
    % Only the remaining entries contribute to the Euclidean norm.
    if nnz(imag(Axplusb.basis(1:n:end,:)))
        error('YALMIP:cone:ComplexAxis','The cone axis must be real.')
    end
    tail = extsubsref(Axplusb,2:n,1:m);
    Axplusb = [real(Axplusb);imag(tail)];
end

try
    if nargin == 2
        y = [cxplusd;Axplusb];
    else
        y = [Axplusb];
    end
    if size(Axplusb,2)>1
        y.typeflag = 54; % Stacked cones
    else
        y.typeflag = 4;
    end
    y = lmi(y);
catch
    error(lasterr)
end
