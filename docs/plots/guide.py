# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import re
from style import docs

def shared(text, numbers):
    # Bind each typed figure to its meaning, and say which ones no longer agree with the data.
    def link(key, pattern):
        old = set(re.findall(pattern, text))
        if len(old) != 1:
            raise ValueError(f'Check {key} in the method advice.')
        actual = numbers[key]['value']
        if old != {str(actual)}:
            print(f'Check {key} in the module help. Expected {actual}.')
        return re.sub(pattern, f'[{key}](@number)', text)

    text = link('etdRisk', r'(?<=about )\d+\.\d+(?=\s+times)')
    text = link('krogstadRisk', r'(?<=with )\d+\.\d+(?=\s+times)')
    text = link('pairPeriods', r'(?<=over )\d+(?=\s+periods)')
    text = link('savedShare', r'(?<=adaptive step, )\d+ to \d+ %')
    text = link('pairRange', r'(?<=took )\d+\.\d+ to \d+\.\d+(?=\s+times)')
    text = link('lowShare', r'(?<=line needed )\d+ to \d+ %')
    text = link('otherShare', r'(?<=second line )\d+ to \d+ %')
    text = link('target', r'10⁻⁶')
    return text

def write_pages(numbers):
    # Keep both method tables and their column definitions with the module help.
    source = (docs.parent/'src/WaveTimeSteppers.jl').read_text()
    which = source.split('# Which method\n',1)[1].split('# Example\n',1)[0].strip()
    short, long = which.split('All methods can take equal steps',1)
    template = (docs/'choose.md.in').read_text()
    text = template.replace('{{short}}',shared(short.strip(), numbers)).replace('{{long}}','All methods can take equal steps'+long)
    (docs/'src/choose.md').write_text(text)

    # The three examples form one Julia session. Only installation is a
    # reader action. Each prints its rounded answer, which every documentation build checks.
    front, _ = (docs.parent/'README.md').read_text().split('## Choose a method', 1)
    crest = numbers['crestHeight']['value']
    if front.count(crest) != 1:
        raise ValueError(f'Check the breather peak in README. Expected {crest}.')
    front = front.replace(crest, '[crestHeight](@number)')
    front += (docs/'index.md.in').read_text().split('\n', 1)[1]
    front = front.replace('```julia','```text',1)
    answers = [('(computed = maximum(abs, field(u)), exact = 1 + √2)',
                'println(round.((maximum(abs, field(u)), 1 + √2); digits = 6))', '(2.414214, 2.414214)'),
               ('[maximum(abs, field(v)) for v in run.samples]',
                'println([round(maximum(abs, field(v)); digits = 4) for v in run.samples])', '[1.6406, 2.4142]'),
               ('(computed = η[1], exact = π/4)',
                'println(round.((η[1], π/4); digits = 6))', '(0.785398, 0.785398)')]
    parts = front.split('```julia\n')
    assert len(parts)==4
    front = parts[0]
    for fragment, (last, printed, answer) in zip(parts[1:],answers):
        code, prose = fragment.split('```',1)
        assert code.endswith(last+'\n')
        front += '```jldoctest firstwave\n'+code.removesuffix(last+'\n')+printed+'\n\n# output\n\n'+answer+'\n```'+prose
    (docs/'src/index.md').write_text(front)
