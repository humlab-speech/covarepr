% Conditioning twin (plan principle 1): how far does cpp move when the input is perturbed by ~1 ulp-scale noise?
inputs = fx_inputs();
rng(3);
for i = 1:numel(inputs)
    c = inputs(i);
    if numel(c.x) < 2000, continue; end
    a = cpp(c.x, c.fs, 0, 'mean'); b = cpp(c.x .* (1 + 1e-15*randn(size(c.x))), c.fs, 0, 'mean');
    s = cpp(c.x, c.fs, 1, 'mean'); t = cpp(c.x .* (1 + 1e-15*randn(size(c.x))), c.fs, 1, 'mean');
    fprintf('probe %-14s std max|d|=%.2e (peak %.2f)   smooth max|d|=%.2e\n', c.id, max(abs(a(:,1)-b(:,1))), max(abs(a(:,1))), max(abs(s(:,1)-t(:,1))));
end
