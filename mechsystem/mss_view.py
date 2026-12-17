# this produces a 3D view of a MassSpringSystem3d with pythreejs (based on mass_spring.ipynb)
# masses: red, fixes: blue, springs: cyan, distance constraints (rods): orange
from time import sleep
from pythreejs import *


def _p(pos):
    return (pos[0], pos[1], pos[2])


class MSSView:
    def __init__(self, mss, width=600, height=400, camera=(10, 6, 10), radius=0.1):
        self.mss = mss
        self.masses = [Mesh(SphereBufferGeometry(radius, 16, 16),
                            MeshStandardMaterial(color='red'), position=_p(m.pos))
                       for m in mss.masses]
        self.fixes = [Mesh(SphereBufferGeometry(radius, 16, 16),
                           MeshStandardMaterial(color='blue'), position=_p(f.pos))
                      for f in mss.fixes]
        children = [*self.masses, *self.fixes]

        self.springs = None
        if len(mss.springs) > 0:
            self.springs = LineSegments2(LineSegmentsGeometry(positions=self._segments(mss.springs)),
                                         LineMaterial(linewidth=2, color='cyan'))
            children.append(self.springs)
        self.rods = None
        if len(mss.constraints) > 0:
            self.rods = LineSegments2(LineSegmentsGeometry(positions=self._segments(mss.constraints)),
                                      LineMaterial(linewidth=5, color='orange'))
            children.append(self.rods)

        cam = PerspectiveCamera(position=list(camera), aspect=width/height)
        children += [AxesHelper(1), cam, DirectionalLight(position=[0, 10, 10]), AmbientLight()]
        self.renderer = Renderer(camera=cam, scene=Scene(children=children),
                                 controls=[OrbitControls(controlling=cam)],
                                 width=width, height=height)

    def _segments(self, items):
        return [[_p(self.mss[c.connectors[0]].pos), _p(self.mss[c.connectors[1]].pos)] for c in items]

    def update(self):
        for m, mvis in zip(self.mss.masses, self.masses):
            mvis.position = _p(m.pos)
        if self.springs is not None:
            self.springs.geometry = LineSegmentsGeometry(positions=self._segments(self.mss.springs))
        if self.rods is not None:
            self.rods.geometry = LineSegmentsGeometry(positions=self._segments(self.mss.constraints))

    def animate(self, frames, dt, steps, pause=0.01, record=None):
        """simulate frames*dt; record(t) is called after every frame, e.g. to store data"""
        for i in range(frames):
            self.mss.simulate(dt, steps)
            self.update()
            if record is not None:
                record((i + 1) * dt)
            sleep(pause)