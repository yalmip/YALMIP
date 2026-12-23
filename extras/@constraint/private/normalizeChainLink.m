function Z = normalizeChainLink(Z)
% Keep each endpoint in its original shape for the next comparison.
if isa(Z,'ndsdpvar')
    Z = sdpvar(Z);
elseif isa(Z,'double')
    % A constant link either raises an error or contributes no constraint.
    Z = constraint(Z,'>=',0);
end
