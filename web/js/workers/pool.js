// The core worker's queue of jobs for the score workers.

// One job being computed and one waiting, so a worker never idles on a round trip.
const JOBS_PER_WORKER = 2;

export class Pool {
  #slots = [];
  #queue = [];
  #running = new Map();
  #nextJob = 1;
  #failure = null;
  #recycle;

  /** @param {() => void} recycle asks the main thread for new score workers */
  constructor(recycle) {
    this.#recycle = recycle;
  }

  get size() {
    return this.#slots.length;
  }

  /**
   * Adopt a new set of score workers. Jobs of operations still alive are run
   * again on them; with `failure` there are none, and every job is rejected.
   */
  connect(ports, failure) {
    for (const { port } of this.#slots) port.close();
    this.#slots = ports.map((port) => {
      const slot = { port, load: 0 };
      port.onmessage = ({ data }) => this.#receive(slot, data);
      return slot;
    });
    this.#failure = failure ? new Error(failure) : null;
    const interrupted = [...this.#running.values()];
    this.#running.clear();
    this.#queue.unshift(...interrupted);
    if (this.#failure) {
      for (const job of this.#queue.splice(0)) job.reject(this.#failure);
    }
    this.#pump();
  }

  /**
   * `make()` returns `{message, transfer}` and is called only when a worker is
   * free, so queued jobs hold no spectrum data.
   */
  run(op, make, urgent = false) {
    return new Promise((resolve, reject) => {
      const error = op.error ?? this.#failure;
      if (error) {
        reject(error);
        return;
      }
      const job = { id: this.#nextJob++, op, make, resolve, reject };
      if (urgent) this.#queue.unshift(job);
      else this.#queue.push(job);
      this.#pump();
    });
  }

  /** Reject every job of an aborted operation. */
  drop(op) {
    this.#queue = this.#queue.filter((job) => {
      if (job.op !== op) return true;
      job.reject(op.error);
      return false;
    });
    for (const [id, job] of this.#running) {
      if (job.op !== op) continue;
      this.#running.delete(id);
      job.reject(op.error);
    }
  }

  #pump() {
    while (this.#queue.length) {
      let free = null;
      for (const slot of this.#slots) {
        if (slot.load < JOBS_PER_WORKER && (!free || slot.load < free.load)) free = slot;
      }
      if (!free) return;
      const job = this.#queue.shift();
      try {
        const { message, transfer } = job.make();
        free.port.postMessage({ job: job.id, ...message }, transfer);
        free.load++;
        this.#running.set(job.id, job);
      } catch (error) {
        job.reject(error);
      }
    }
  }

  #receive(slot, { job: id, value, error }) {
    slot.load--;
    if (error?.fatal && this.#slots.includes(slot)) {
      this.#slots = this.#slots.filter((other) => other !== slot);
      this.#recycle();
    }
    // Absent when the job's operation was aborted meanwhile.
    const job = this.#running.get(id);
    if (job) {
      this.#running.delete(id);
      if (error) job.reject(new Error(error.message));
      else job.resolve(value);
    }
    this.#pump();
  }
}
