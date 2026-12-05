here = fileparts(mfilename('fullpath')); root = fullfile(here, '..', '..', '..'); cd(root); root = pwd;
ents = {};
for d = {'envelope','glottalsource','formant','sinusoidal','spectrum','vocoder','voiceactivity','misc','feature_extraction'}
    l = dir(fullfile(root, d{1}, '**', '*.m'));
    p = fullfile({l.folder}, {l.name});
    ents = [ents, p(~contains(p, [filesep 'private' filesep]) & ~contains(p, [filesep 'filterbanks' filesep]))]; %#ok<AGROW>
end
fid = fopen(fullfile(here, 'reports', 'dependencies.txt'), 'w');
try
    [f, pr] = matlab.codetools.requiredFilesAndProducts(ents);
    fprintf(fid, '# Products\n'); for i = 1:numel(pr), fprintf(fid, '%s\n', pr(i).Name); end
    fprintf(fid, '\n# Files\n'); rel = erase(f, [root filesep]); fprintf(fid, '%s\n', rel{:});
catch err
    fprintf(fid, 'ERROR: %s\n', err.message); fclose(fid); rethrow(err);
end
fclose(fid);
