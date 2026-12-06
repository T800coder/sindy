function e = relErr(pred, ref)
%RELERR  Range-normalised RMS error (fraction): RMS(pred - ref)/(max ref - min ref).
e = sqrt(mean((pred(:) - ref(:)).^2)) / (max(ref(:)) - min(ref(:)));
end
