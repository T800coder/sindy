function iSel = ruleR4(err, stable)
%RULER4  Knee rule. Models must be ordered from largest to smallest lambda.
%   err: validation error of each model; stable: logical (unstable models are
%   discarded first; pass all true to skip that step). Returns the index of the
%   model just after the largest drop in log10(error).
keep = find(stable(:)' & isfinite(err(:)'));
e = max(err(keep), 1e-300);
drops = log10(e(1:end-1)) - log10(e(2:end));
[~, j] = max(drops);
iSel = keep(j + 1);
end
