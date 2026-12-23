function X = dual2cell(dual_vec,K)
%DUAL2CELL Internal function for organizing dual data 

row = 1;

X.f = dual_vec(row:row+K.f-1);
row = row + K.f;

X.l = dual_vec(row:row+K.l-1);
row = row + K.l;

for k = 1:length(K.q)
    X.q{k} = dual_vec(row:row+K.q(k)-1);
    row = row + K.q(k);
end

for k = 1:length(K.r)
    X.r{k} = dual_vec(row:row+K.r(k)-1);
    row = row + K.r(k);
end

% Cone order follows lmi2sedumistruct. The exponent in the last row
% of each power cone is a constant parameter with no multiplier.
if K.e
    X.e = reshape(dual_vec(row:row+3*K.e-1),3,K.e);
    row = row+3*K.e;
end
if any(K.p)
    for k = 1:length(K.p)
        n = K.p(k)-1;
        X.p{k} = dual_vec(row:row+n-1);
        row = row+n;
    end
end

for k = 1:length(K.s)
    X.s{k} = mat(dual_vec(row:row+K.s(k)^2-1));
    row = row + K.s(k)^2;
end

function Y = mat(X)
n = sqrt(length(X));
Y = reshape(X,n,n);

