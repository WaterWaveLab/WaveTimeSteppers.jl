// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#import "methods.typ": coefficients

= The long tables of coefficients <long-tables>

@tsitouras-table to @verner9-table complete @lawson-tables. A row gives the number of a stage, its node $c_j$ and the coefficients $a_(j l)$ that differ from zero. The last two rows hold the weights $b_j$ of the result and $b_j^star$ of its companion. All numbers but those of Tsitouras are exact. The tests of the library compare every entry with the coefficients in its code, and check the conditions for the order of both formulas.

#figure(kind:table,placement:none,coefficients("stagesTsitouras"),caption:[The pair #name("LawsonTsit54") of orders five and four, rounded to twenty digits.]) <tsitouras-table>

#figure(kind:table,placement:none,coefficients("stagesVerner6"),caption:[The pair `LawsonVerner(6)` of orders six and five. Stages 6 and 7 stand in the reverse order in Verner's paper.]) <verner6-table>

#figure(kind:table,placement:none,coefficients("stagesVerner7"),caption:[The pair `LawsonVerner(7)` of orders seven and six.]) <verner7-table>

#figure(kind:table,placement:none,coefficients("stagesVerner8"),caption:[The pair `LawsonVerner(8)` of orders eight and seven.]) <verner8-table>

#figure(kind:table,placement:none,coefficients("stagesVerner9"),caption:[The pair `LawsonVerner(9)` of orders nine and eight.]) <verner9-table>
