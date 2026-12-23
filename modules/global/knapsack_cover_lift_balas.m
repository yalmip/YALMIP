function q = knapsack_cover_lift_balas(a,Cset)
Nset = setdiff(1:length(a),Cset);
[~,S] = knapsackPrefixBounds(sort(a(Cset),'descend'));
% Comparing one stored coefficient with another requires no summation.
S(1) = max(a(Cset));
S = [0 S(:)'];
q = zeros(1,length(a));
q(Cset)=1;
for k = Nset
    lambda = max(find(a(k) >= S))-1;
    q(k) = lambda;
end
