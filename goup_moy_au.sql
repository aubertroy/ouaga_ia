
\copy 
(
select  distinct b.forageid, b.utm_east, b.utm_north, b.utm_rl
from lefa_selection a, public.collets2 b
where a.forageid = b.forageid 
order by b.forageid, b.utm_east, b.utm_north, b.utm_rl
)
to 'd:/python/ouaga/outputs/vtk/collets.csv' WITH (FORMAT CSV, HEADER, DELIMITER ',');
/*
select  distinct b.forageid, b.utm_east, b.utm_north, b.utm.rl
from lefa_selection a, public.collets2 b
where a.forageid = b.forageid 
order by b.forageid, b.utm_east, b.utm_north, b.utm.rl
)
to 'd:/python/ouaga/outputs/vtk/collets.csv' WITH (FORMAT CSV, HEADER, DELIMITER ',');

*/
/*
select  distinct a.forageid, b.profondeur, b.direction, b.pendage
from lefa_selection a, public.arpentage b
where a.forageid = b.forageid 
group by distinct a.forageid,  b.profondeur, b.direction, b.pendage
order by a.forageid
*/


/*
\copy 
(

select  distinct b.forageid, b.m_de, b.m_a, avg (c.dosage)
from lefa_selection a, public.echn2 b, public.analyses2 c 
where a.forageid = b.forageid 
and c.forageid = b.forageid
and c.forageid = a.forageid
and b.echnid = c.echnid
group by distinct b.forageid, b.m_de, b.m_a
order by b.forageid, b.m_de;
)
to 'd:/python/ouaga/outputs/vtk/analyses.csv' WITH (DELIMITER ',');

select  distinct a.forageid, b.profondeur, b.direction, b.pendage
from lefa_selection a, public.arpentage b
where a.forageid = b.forageid 
group by distinct a.forageid,  b.profondeur, b.direction, b.pendage
order by a.forageid
)
to 'd:/python/ouaga/outputs/vtk/arpentage.csv' WITH (FORMAT CSV, HEADER, DELIMITER ',');


*/