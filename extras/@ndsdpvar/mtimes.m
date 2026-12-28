function F = mtimes(X,Y)
% MTIMES (overloaded)

if isa(X,'ndsdpvar')
    F = X;
    a = Y;
else
    F = Y;
    a = X;
end
if numel(a)~=1
    error('Only scalar multiplication allowed on nD objects');
elseif isa(a,'sdpvar')
    F = F.*a;
elseif a==0
    F = zeros(size(F));
else
    if isa(a,'integer')
        a = double(a);
    end
    F.basis = F.basis*a;
    F.conicinfo = [0 0];
end
