function Es = simErr(Xi, E, starts, Xref, t, Tlist)
% E_sim(T) for each T in Tlist: solve from each start to max(T), compare states
Tmax = max(Tlist);  m = t <= Tmax + 1e-12;  tt = t(m);
Es = zeros(1, numel(Tlist));  acc = zeros(size(starts,1), numel(Tlist));
for v = 1:size(starts,1)
    [Xs, ok] = simLorenzModel(Xi, E, starts(v,:), tt);
    if ~ok; Es(:) = Inf; return; end
    for q = 1:numel(Tlist)
        w = tt <= Tlist(q) + 1e-12;
        acc(v,q) = varErr(Xs(w,:), Xref{v}(w,:));
    end
end
Es = mean(acc, 1);
end
