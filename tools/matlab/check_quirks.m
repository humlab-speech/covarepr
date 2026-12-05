% Does the per-file extraction still return a table when F0max is supplied?
f = 'howtos/arctic_a0007.wav';
cases = {struct('features', {{'f0'}}, 'save_csv', false), struct('features', {{'f0'}}, 'save_csv', false, 'F0max', 400)};
for i = 1:2
    try
        r = COVAREP_feature_formant_extraction_perfile(f, cases{i});
        fprintf('case %d: returned %s, %d rows\n', i, class(r), size(r,1));
    catch err
        fprintf('case %d: error: %s\n', i, err.message);
    end
end
