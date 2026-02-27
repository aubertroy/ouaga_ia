from tokenize import group


host="192.168.187.80"
database="ouaga"
user="charles"
password="stereo"
table_name="public.lefa_selection"
column_name="jeux"
primary_key="id2"
collets = 'public.collets2'
analyses = 'public.analyses2'
arpentage = 'public.arpentage'
chemin = r"d:\python\ouaga\outputs\vtk"
chemin_vti = r"d:\python\ouaga\outputs\vti"

BBOX = None  # xmin, xmax, ymin, ymax, zmin, zmax

sql_collets = 'select  distinct b.forageid, b.utm_east, b.utm_north, b.utm_rl' + \
              'from lefa_selection a, public.collets2 b ' + \
              'where a.forageid = b.forageid ' + \
              'order by b.forageid, b.utm_east, b.utm_north, b.utm_rl'


sql_analyses = 'select  distinct b.forageid, b.m_de, b.m_a, avg (c.dosage) ' + \
              'from lefa_selection a, public.echn2 b, public.analyses2 c ' + \
              'where a.forageid = b.forageid ' + \
              'and c.forageid = b.forageid ' + \
              'and c.forageid = a.forageid ' + \
              'and b.echnid = c.echnid ' + \
              'group by distinct b.forageid, b.m_de, b.m_a ' + \
              'order by b.forageid, b.m_de;'

sql_arpentage = 'select  distinct a.forageid, b.profondeur, b.direction, b.pendage ' + \
                'from lefa_selection a, public.arpentage b ' + \
                'where a.forageid = b.forageid ' + \
                'group by distinct a.forageid,  b.profondeur, b.direction, b.pendage ' + \
                'order by a.forageid'

sql_vti =   'select d.forageid, d.utm_east, d.utm_north, d.utm_rl,  b.m_de, b.m_a, avg(c.dosage) as dosage,' +\
            'e.direction, e.pendage, avg (c.dosage)' +\
            'from lefa_selection a, public.echn2 b, public.analyses2 c, collets2 d, arpentage e ' +\
            'where a.forageid = b.forageid ' +\
            'and c.forageid = b.forageid ' +\
            'and c.forageid = a.forageid ' +\
            'and d.forageid = a.forageid ' +\
            'and e.forageid = a.forageid ' +\
            'and b.echnid = c.echnid ' +\
            'group by distinct  d.forageid, d.utm_east, d.utm_north, d.utm_rl,  b.m_de, b.m_a, e.direction, ' +\
                               'e.pendage ' +\
            'order by d.forageid, b.m_de'


