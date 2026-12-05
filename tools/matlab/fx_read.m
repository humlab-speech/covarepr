function v = fx_read(file)
% Read a float64 array that fx_save wrote to file.gz
t = tempname; mkdir(t); cleanup = onCleanup(@() rmdir(t, 's'));
copyfile([file '.gz'], t); [~, n, e] = fileparts(file);
[status, out] = system(['gzip -d "' fullfile(t, [n e '.gz']) '"']); assert(status == 0, 'gzip: %s', out);
fid = fopen(fullfile(t, [n e])); assert(fid > 0, 'missing %s', file); v = fread(fid, inf, 'double'); fclose(fid);
end
