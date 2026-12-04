import re
src = open('tb.sv').read()
lines = src.split('\n')
out = []
for i, l in enumerate(lines):
    if re.search(r'\b(overflow|lhs|is_inf|exp_sum|limit_|underflow)\b', l):
        out.append(f"{i+1}: {l}")
print('\n'.join(out))
