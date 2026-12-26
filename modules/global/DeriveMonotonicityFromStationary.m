function monotonicity = DeriveMonotonicityFromStationary(properties,xL,xU)

monotonicity = 'none';
points = bmibnb_stationary_points(properties.stationary,xL,xU);
if isempty(points)
    return
end
if isequal(properties.convexity,'convex')
    if xU <= min(points)
        monotonicity = 'decreasing';
    elseif xL >= max(points)
        monotonicity = 'increasing';
    end
elseif isequal(properties.convexity,'concave')
    if xU <= min(points)
        monotonicity = 'increasing';
    elseif xL >= max(points)
        monotonicity = 'decreasing';
    end
end
