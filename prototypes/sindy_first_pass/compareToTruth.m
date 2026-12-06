function compareToTruth(names, Xi, trueNames, trueVals, header)
%COMPARETOTRUTH  Print the SINDy result beside the known answer.
%   This table is your presentation slide. Print it, screenshot it, show it.
fprintf('---- %s ----\n', header);
fprintf('   %-12s %13s %13s %10s\n', 'term', 'SINDy found', 'derived', 'error');
shown = false(1, numel(names));
for k = 1:numel(names)
    hit = find(strcmp(names{k}, trueNames), 1);
    tval = 0;  if ~isempty(hit), tval = trueVals(hit); end
    if Xi(k) ~= 0 || tval ~= 0
        shown(k) = true;
        if tval ~= 0
            e = sprintf('%8.2f%%', abs(Xi(k)-tval)/abs(tval)*100);
        else
            e = '  spurious';
        end
        fprintf('   %-12s %13.4f %13.4f %10s\n', names{k}, Xi(k), tval, e);
    end
end
fprintf('   (%d of %d library terms survived pruning)\n\n', nnz(Xi), numel(names));
end
