function saveData(file, varargin)
%SAVEDATA  save(file, name1, value1, ...) with the large-file format when available.
S = struct();
for k = 1:2:numel(varargin); S.(varargin{k}) = varargin{k+1}; end
try
    save(file, '-struct', 'S', '-v7.3');
catch
    save(file, '-struct', 'S');
end
end
