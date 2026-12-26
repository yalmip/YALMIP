function yes = isBinaryPattern(X,binary)
% A Hamming distance cut requires binary-valued entries. Repeated bits,
% their complements and constant zero/one rows are valid patterns too.
yes = all(ismember(getvariables(X),binary));
if yes
    B = getbase(X);
    c = B(:,1);
    A = B(:,2:end);
    a = sum(A,2);
    yes = all(sum(A~=0,2)<=1 & (c==0 | c==1) & (a==0 | a==1-2*c));
end
