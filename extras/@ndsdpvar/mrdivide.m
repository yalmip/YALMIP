function Z = mrdivide(X,Y)
% MRDIVIDE (overloaded)

if numel(Y)~=1
    error('Only scalar division allowed on nD objects');
end
Z = X./Y;
