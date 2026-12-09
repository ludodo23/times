# Time conventions

TimePoint stores a split Julian date on the continuous TAI scale. DeltaTime represents SI seconds. UTC accessors use quasi-JD: the fractional part measured from midnight spans the actual UTC day length, including leap seconds. Use calendar_to_utc and utc_to_calendar for UTC calendars; calendar_to_jd and jd_to_calendar are uniform-day Gregorian conversions. This changes the interpretation of UTC JD inputs on leap-second days. TT and TAI factories do not round-trip through UTC.

The built-in UTC conversion table supports dates from 1972 onward; earlier UTC conversions throw. The last known offset is extrapolated until the table is updated. DUT1 is supplied by the caller and must be refreshed when changing epochs. UT1 inverse conversion with a fixed DUT1 cannot disambiguate overlapping nominal UTC labels at a leap boundary. Provider integration and TDB validation remain separate tickets.

Avoid total() when performing precision-sensitive arithmetic. Split JD retains small offsets; the actual resolution depends on the split and magnitude. The tests target 10 ns near J2000 and SI-second arithmetic across the 2016 leap second. C++ validation is required before merge.
