function monotonicity = DeriveMonotonicityFromShape(properties,xL,xU)

monotonicity = 'none';
points = bmibnb_stationary_points(properties.stationary,xL,xU);
if isempty(points)
    return
end
if isequal(properties.shape,'bell-shape')
    if xU <= min(points)
        monotonicity = 'increasing';
    elseif xL >= max(points)
        monotonicity = 'decreasing';
    end
elseif isequal(properties.shape,'v-shape')
    if xU <= min(points)
        monotonicity = 'decreasing';
    elseif xL >= max(points)
        monotonicity = 'increasing';
    end
end
