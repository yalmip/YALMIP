function [BilinearizeringConstraints,failure] = deriveBilinearizing(Fi,w,order)

if nargin < 3
    order = 1;
end

BilinearizeringConstraints = ([]);
failure = 0;
Fi = sdpvar(Fi);
if is(Fi,'hermitian')
    Fi = Fi(find(triu(ones(length(Fi)))));
end
Fi = Fi(:);

for i = 1:length(Fi)
    pij = Fi(i);
    [c,v] = coefficients(pij,w);
    for k = 1:length(c)
        if degree(v(k)) > order
            if isa(c(k),'double')
                if abs(c(k))>0
                    failure = 1;
                    return
                end
            else
                % Even a small coefficient can multiply an arbitrarily
                % large uncertainty. Normalize the equation as a whole.
                ck = c(k);
                scale = max(abs(nonzeros(getbase(ck))));
                if ~isempty(scale)
                    if scale~=1
                        ck = ck/scale;
                    end
                    BilinearizeringConstraints = BilinearizeringConstraints + (ck == 0);
                end
            end
        end
    end
end
