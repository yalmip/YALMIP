function value = scaledExponential(scale,exponent)
% Evaluate scale.*exp(exponent) for positive scales of the same size.
% Preserve ordinary products near the cone boundary. Move the scale
% inside the exponential only when exp itself loses its normal range.
value = scale.*exp(exponent);
outside = exponent > log(realmax) | exponent < log(realmin);
if any(outside(:))
    value(outside) = exp(log(scale(outside))+exponent(outside));
end
