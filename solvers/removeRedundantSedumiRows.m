function [F,K,removed] = removeRedundantSedumiRows(F,K)
% SeDuMi can have trouble with an LP row repeated on an SDP diagonal.
removed = [];
if ~K.l || ~any(K.s)
    return
end
top = startofSDPCone(K);
diagonal = zeros(sum(K.s),1);
offset = 0;
for n = K.s(:)'
    diagonal(offset+(1:n)) = top+(0:n-1)*(n+1);
    top = top+n^2;
    offset = offset+n;
end
lp = K.f+(1:K.l)';
keys = F*randn(size(F,2),1);
lp = lp(ismember(keys(lp),keys(diagonal)));
if ~isempty(lp)
    matched = ismemberRowsByKey(F(lp,:),F(diagonal,:),keys(lp),keys(diagonal));
    removed = lp(matched);
    F(removed,:) = [];
    K.l = K.l-numel(removed);
end
