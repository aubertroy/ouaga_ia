/*
UPDATE public.analyses2 a
SET dosage =
  CASE
    WHEN btrim(a.dosagetxt) ~ '^-?[0-9]+([.,][0-9]+)?$'
    THEN replace(btrim(a.dosagetxt), ',', '.')::double precision
    ELSE NULL
  END;
  */
/*
select a.forageid, m_de, m_a, avg(dosage)
	from analyses2 a, echn2 b
	where a.forageid = b.forageid
	and a.echnid = b.echnid
	and a.forageid = 'SK10_6'
	group by a.forageid, m_de, m_a
	order by a.forageid, m_de, m_a
*/

select a.forageid, m_de, m_a, a.echnid, a.dosage
	from analyses2 a, echn2 b
	where a.forageid = b.forageid
	and a.echnid = b.echnid
	and a.forageid = 'SK10_6'
	order by a.forageid, m_de, m_a
