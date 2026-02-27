select d.forageid, d.utm_east, d.utm_north, d.utm_rl,  b.m_de, b.m_a, avg(c.dosage) as dosage,
        e.direction, e.pendage
from lefa_selection a, public.echn2 b, public.analyses2 c, collets2 d, arpentage e
where c.forageid = b.forageid
and c.forageid = a.forageid
and d.forageid = a.forageid
and e.forageid = a.forageid
and b.echnid = c.echnid
group by distinct  d.forageid, d.utm_east, d.utm_north, d.utm_rl,  b.m_de, b.m_a, 
                    e.direction, e.pendage
order by d.forageid, b.m_de;
--and a.forageid = 'SK10_6'
/*
select   d.forageid, d.utm_east, d.utm_north, d.utm_rl,  b.m_de, b.m_a, e.direction,
                 e.pendage, c.dosage
from lefa_selection a, public.echn2 b, public.analyses2 c, collets2 d, arpentage e
where a.forageid = b.forageid 
and c.forageid = b.forageid
and c.forageid = a.forageid
and d.forageid = a.forageid
and e.forageid = a.forageid
and b.echnid = c.echnid
and a.forageid = 'SK10_6'
--group by distinct  d.forageid, d.utm_east, d.utm_north, d.utm_rl,  b.m_de, b.m_a, e.direction,
--                 e.pendage, c.dosage
order by d.forageid, b.m_de;
*/