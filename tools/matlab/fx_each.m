function fx_each(group, variants, fun, tier)
% variants: N-by-2 cell {name, params struct}. For every input and variant saves params, the
% struct returned by fun(c, params), id, and fn = 'ok'; or fn = 'error' with the message.
% An empty struct from fun (no fields) skips the case. tier defaults to fx_tier(): core under
% CVP_FULL=0, full under CVP_FULL=1/CVP_SVD=1.
if nargin < 4 || isempty(tier), tier = fx_tier(); end
warning('off', 'all');
inputs = fx_inputs();
for i = 1:numel(inputs)
    for v = 1:size(variants, 1)
        p = variants{v,2};
        try
            out = fun(inputs(i), p);
            if isempty(fieldnames(out)), continue; end
            out.fn = 'ok';
        catch err
            out = struct('fn', 'error', 'message', err.message);
            fprintf('%s %s %s: %s\n', group, inputs(i).id, variants{v,1}, strtok(err.message, newline));
        end
        for f = fieldnames(p)', out.(f{1}) = p.(f{1}); end
        out.id = inputs(i).id;
        caseid = [inputs(i).id '__' variants{v,1}];
        meta = fx_meta(group, caseid, tier, inputs(i).id, inputs(i).id, ...
            inputs(i).fs, numel(inputs(i).x) / inputs(i).fs);
        fx_save(group, caseid, out, fx_root(), meta);
    end
end
end
