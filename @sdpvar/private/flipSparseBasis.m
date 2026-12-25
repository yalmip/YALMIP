function B = flipSparseBasis(B,sz,dim)
% Reflect only the stored coefficient positions along the selected axis.
[i,j,v] = find(B);
[r,c] = ind2sub(sz,i);
if dim == 1
    r = sz(1)+1-r;
else
    c = sz(2)+1-c;
end
B = sparse(r+(c-1)*sz(1),j,v,size(B,1),size(B,2));
