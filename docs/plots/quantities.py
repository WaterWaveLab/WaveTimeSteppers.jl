# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Round measured quantities once, keeping significant trailing zeroes."""
from decimal import Decimal

superscript = str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹')

def power(exponent):
    return '10' + str(exponent).translate(superscript)

def tolerance(value):
    mantissa, exponent = f'{float(value):e}'.split('e')
    assert float(mantissa)==1
    return power(int(exponent))

def measured(value, digits=2):
    x = float(value)
    if not x:
        return '0'
    mantissa, exponent = f'{abs(x):.{digits-1}e}'.split('e')
    exponent = int(exponent)
    sign = '−' if x < 0 else ''
    if -3 <= exponent <= 3 and float(mantissa)*10**exponent <= 1000:
        return sign + format(Decimal(mantissa).scaleb(exponent),'f')
    return sign + mantissa + ' × ' + power(exponent)

def time_text(t):
    x = float(f'{float(t):.3g}')
    return f'{x:,.0f}' if x >= 1e4 else f'{x:g}'
