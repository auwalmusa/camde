These files are the results under the former 2% gradient cutoff (Euler: a window is solved only if its largest gradient is at least 2% of the map maximum; SPI: region limited to analytic signal at least 2% of its maximum).
The cutoff was removed from both methods on 17 Dec 2026, after results had been seen (post hoc); docs/protocol.md, section 7, says why. The files are exact copies of what the scripts of that time wrote.
Depths in them are as their own keys state (below ground unless a key says below_sensor; sensor clearance 80 m).
euler_validation.png also used the former 2% cutoff.
sensitivity_6d.json and sensitivity_6d.log are the run of 16 Dec 2026, the sensitivity study behind the decision to remove the cutoff. The present study, with no cutoff in its base, is cases/itakpe/analyses/sensitivity_window_cell.json.
spi_rule_validation.json and spi_rule_validation_log.txt compare the present SPI rule with the earlier one as it stood under the cutoff.
