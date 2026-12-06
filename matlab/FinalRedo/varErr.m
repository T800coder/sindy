function e = varErr(pred, ref)
% Rel (fraction) for each variable with its own band, averaged over the variables
e = mean(arrayfun(@(j) relErr(pred(:,j), ref(:,j)), 1:size(ref,2)));
end
