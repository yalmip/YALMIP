function F = int(f,x,from,to)
% INT Integration of polynomial SDPVAR object
%
% F = int(f) Integrate w.r.t first variable
% F = int(f,x) Integrate w.r.t x
% F = int(f,x,u,v) Integrate w.r.t x from u to v
%
% sdpvar x1 x2
% p = 4*x1^4 + x1*x2;
% int(p) returns  0.25*x1^2*x2^2+0.8*x1^5*x2
% int(p,[x1 x2]) returns  0.25*x1^2*x2^2+0.8*x1^5*x2
% int(p,x1) returns 0.8*x1^5 + 0.5x1^2*x2
% sdpvar s t
% int(p,[x1],s,t) returns 0.8*t^5-0.8*s^5+0.5*x2*t^2-0.5*x2*s^2
% int(p,[x1 x2],[0 0],[1 1]) returns 1.05
% int(p,[x2],[0],[2]) returns 2*x1+8*x1^4
%
% See also JACOBIAN, HESSIAN, SDISPLAY

if nargin < 2
    xi = depends(f);  
    x = recover(xi);
end
% Inside a class method x(:) indexes the object itself. Reshape the
% symbolic matrix explicitly so every entry is integrated.
x = reshape(x,[],1);
n = numel(x);

if nargin < 3
    from = zeros(n,1);
end

if nargin < 4
    to = x;
end

from = reshape(from,[],1);
to = reshape(to,[],1);
if numel(from)==1 && n > 1
    from = repmat(from,n,1);
elseif numel(from) ~= n
    error('The lower integration bound is inconsistent with the integrand dimension');
end

if numel(to)==1 && n > 1
    to = repmat(to,n,1);
elseif numel(to) ~= n
    error('The upper integration bound is inconsistent with the integrand dimension');
end

F = int_sdpvar(f,x,from,to);
if isnumeric(F)
    F = full(F);
end
