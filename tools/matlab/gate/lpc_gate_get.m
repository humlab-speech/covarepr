function [sens, m, p] = lpc_gate_get()
global LPC_GATE
if isempty(LPC_GATE), sens = []; m = []; p = []; return; end
sens = LPC_GATE.sens;
m = LPC_GATE.m;
p = LPC_GATE.p;
lpc_gate_reset();
end
