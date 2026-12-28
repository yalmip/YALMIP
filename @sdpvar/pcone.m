function y = pcone(x,y,z,alpha)
%PCONE Defines a power cone x^alpha y^(1-alpha) > norm(z)
%
% Input
%    x,y       : real scalar SDPVAR objects or doubles
%    z         : real or complex norm argument
%    alpha     : scalar double 0<=alpha<=1
%
% Example
%    F = pcone(x,y,z,alpha)
%
% An alternative syntax with only one argument is also possible
%    F = pcone(Z) # where Z = [x;y;z;alpha]
%
% A vectorized version is also possible
%    F = pcone(Z) # where Z(:,i) = [x;y;z;alpha]
%
% See also @sdpvar/CONE, @sdpvar/EXPCONE

if nargin == 4
    if numel(x)~=1 || numel(y)~=1
        error('YALMIP:pcone:InvalidAxis','The two power cone axes must be scalars. Use pcone(Z) for multiple cones.')
    end
    if ~isnumeric(alpha) || ~isscalar(alpha) || ~isreal(alpha) || ...
            ~isfinite(alpha) || alpha<0 || alpha>1
        error('YALMIP:pcone:InvalidExponent','The power cone exponent must be a real constant in [0,1].')
    end
    x = [x;y;reshape(z,[],1);alpha];
elseif nargin ~= 1
    error('PCONE expects either 1 or 4 arguments.')
end
[n,m] = size(x);
if n < 4
    error('x must be a vector or matrix of height 4 or more ')
end
% The last row of each column is metadata. A variable coefficient
% there would be lost when extracting the solver's cone parameters.
exponents = x.basis(n:n:end,:);
alpha = full(exponents(:,1));
if nnz(exponents(:,2:end)) || any(imag(alpha)) || any(~isfinite(alpha) | alpha<0 | alpha>1)
    error('YALMIP:pcone:InvalidExponent','Each power cone exponent must be a real constant in [0,1].')
end
if ~isreal(x)
    % Only the norm argument can be complex. Keep both axes and the
    % exponent in their original positions in each exported cone.
    rows = reshape(1:n*m,n,m);
    if nnz(imag(x.basis(reshape(rows(1:2,:),[],1),:)))
        error('YALMIP:pcone:ComplexAxis','Both power cone axes must be real.')
    end
    tail = extsubsref(x,3:n-1,1:m);
    x = [real(extsubsref(x,1:n-1,1:m));imag(tail);real(alpha.')];
    n = size(x,1);
    alpha = real(alpha);
end
if any(alpha==0 | alpha==1)
    % The limiting cones have one nonnegative axis and one ordinary
    % second-order cone. Native power cone solvers require 0 < alpha < 1.
    y = lmi([]);
    for a = [0 1]
        columns = find(alpha==a);
        if ~isempty(columns)
            v = extsubsref(x,1+a,columns);
            u = extsubsref(x,[2-a 3:n-1],columns);
            if isnumeric(u)
                % Use the scaled vector norm even for constant cones.
                for k = 1:size(u,2)
                    if ~(u(1,k) >= norm(u(2:end,k)))
                        error('YALMIP:pcone:InfeasibleEndpoint','The constant axis is smaller than the power cone norm.')
                    end
                end
                C = true;
            else
                C = cone(u);
            end
            y = [y,v>=0,C];
        end
    end
    interior = find(alpha>0 & alpha<1);
    if ~isempty(interior)
        % Preserve even a constant block in a mixture of cone types.
        I = reshape(1:n*m,n,m);
        x.basis = x.basis(reshape(I(:,interior),[],1),:);
        x.dim(2) = length(interior);
        y = [y,pcone(x)];
    end
    return
end
y = x;
if m > 1
    y.typeflag = 58;
else
    y.typeflag = 20;
end
y = lmi(y);
