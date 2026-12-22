function vexity = DeriveVexityFromInflection(properties,xL,xU)

% An inflection interval only describes curvature on the continuous
% real branch. A jump at an endpoint can invalidate a chord as well.
vexity = 'none';
if ~isempty(properties.forbidden) && xL < properties.forbidden(2) && xU > properties.forbidden(1)
    return
end
jumps = properties.discontinuity(1:3:end);
if any(xL <= jumps & jumps <= xU)
    return
end

% [point (changes to convex = 1/changes to concave = -1) ... ]
if isa(properties.inflection,'function_handle')
    data = properties.inflection(xL,xU);
    if isempty(data)
        return
    end
    data = [data inf];	
else
    data = properties.inflection;
    data = [data inf];    
end
convex = [data(2:2:end-1)];
points = data(1:2:end);
for k = 1:length(points)-1
    if xL >= points(k) && xU <= points(k+1)        
        if convex(k) == 1
            vexity = 'convex';
            return
        else
            vexity = 'concave';
            return
        end
    end
end
