function fx_save(group, caseid, s, root, meta)
% Save the fields of struct s as gzipped little-endian float64 (column-major) + manifest.json.
% meta is optional scalar metadata (tier, input, signal, fs, ...), see fx_meta.m.
if nargin < 4 || isempty(root)
    root = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', 'fixtures');
end
if nargin < 5, meta = struct(); end
if ~isempty(meta) && ~isstruct(meta)
    error('fx_save: meta must be a struct');
end
for f = fieldnames(meta)'
    v = meta.(f{1});
    if ~(ischar(v) || (isnumeric(v) && isscalar(v)) || (islogical(v) && isscalar(v)))
        error('fx_save: meta.%s must be a char or numeric/logical scalar', f{1});
    end
end
d = fullfile(root, group, caseid);
if ~exist(d, 'dir'), mkdir(d); end
names = fieldnames(s);
fields = struct();
for i = 1:numel(names)
    n = names{i}; v = s.(n);
    if ischar(v)
        fields.(n) = struct('type', 'char', 'value', v);
    elseif isnumeric(v) || islogical(v)
        v = double(full(v));
        if isreal(v)
            put(fullfile(d, [n '.bin']), v); t = 'real';
        else
            put(fullfile(d, [n '.re.bin']), real(v)); put(fullfile(d, [n '.im.bin']), imag(v)); t = 'complex';
        end
        fields.(n) = struct('type', t, 'size', size(v));
    else
        error('fx_save: unsupported class %s for field %s', class(v), n);
    end
end
fid = fopen(fullfile(d, 'manifest.json'), 'w');
fprintf(fid, '%s\n', jsonencode(struct('matlab', version, 'fields', fields, 'meta', meta)));
fclose(fid);
end

function put(file, v)
fid = fopen(file, 'w', 'ieee-le'); assert(fid > 0, 'cannot open %s', file);
fwrite(fid, v, 'double'); fclose(fid);
% gzipped: R CMD check takes some raw float files for executables. -n keeps regeneration diff-free
[status, out] = system(['gzip -nf "' file '"']); assert(status == 0, 'gzip: %s', out);
end
