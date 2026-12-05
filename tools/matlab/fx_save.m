function fx_save(group, caseid, s, root)
% Save the fields of struct s as gzipped little-endian float64 (column-major) + manifest.json
if nargin < 4
    root = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', 'fixtures');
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
fprintf(fid, '%s\n', jsonencode(struct('matlab', version, 'fields', fields)));
fclose(fid);
end

function put(file, v)
fid = fopen(file, 'w', 'ieee-le'); assert(fid > 0, 'cannot open %s', file);
fwrite(fid, v, 'double'); fclose(fid);
% gzipped: R CMD check takes some raw float files for executables. -n keeps regeneration diff-free
[status, out] = system(['gzip -nf "' file '"']); assert(status == 0, 'gzip: %s', out);
end
