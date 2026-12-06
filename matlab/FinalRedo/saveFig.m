function saveFig(fig, base)
%SAVEFIG  Export a figure as PNG (300 dpi) and vector PDF.
try
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
catch
    print(fig, [base '.png'], '-dpng', '-r200');
end
end
